"""Step 3: BSD slope integration vs AFM with spatial blocks, and surface metrology."""

import numpy as np
import pytest

from src import photometric_stereo as ps
from src import surface_metrology as sm


def test_frankot_chellappa_recovers_a_known_surface():
    yy, xx = np.mgrid[0:128, 0:128] / 128.0
    z = np.sin(2 * np.pi * xx) * np.cos(2 * np.pi * yy)
    gy, gx = np.gradient(z)
    rec = ps.frankot_chellappa(gx, gy, lam=0.0)
    assert np.corrcoef(rec.ravel(), z.ravel())[0, 1] > 0.99


def test_even_extension_recovers_a_bump_the_periodic_integral_cannot():
    yy, xx = np.mgrid[0:96, 0:128].astype(float)
    z = np.exp(-((xx - 30) ** 2 + (yy - 24) ** 2) / (2 * 12 ** 2))
    gy, gx = np.gradient(z)
    rec = ps.integrate_slopes(gx, gy)
    assert np.corrcoef(rec.ravel(), z.ravel())[0, 1] > 0.999
    periodic = ps.frankot_chellappa(gx, gy, lam=0.0)
    assert np.corrcoef(rec.ravel(), z.ravel())[0, 1] > np.corrcoef(periodic.ravel(), z.ravel())[0, 1]


def test_flat_block_keeps_the_geometric_gain():
    rng = np.random.default_rng(0)
    rec = rng.normal(size=(80, 80))
    ref = rng.normal(size=(80, 80))
    mask = np.ones((80, 80), dtype=bool)
    _, gain, source = ps.calibrate_height(rec, ref, mask, gain_prior=0.25)
    assert source == "geometric"
    assert gain == pytest.approx(0.25)


def test_relief_block_fits_the_gain_on_the_reference():
    yy, xx = np.mgrid[0:80, 0:80]
    rec = np.sin(xx / 8.0) * np.cos(yy / 11.0)
    ref = 0.4 * rec + 0.01 * xx + 0.002 * yy * yy
    mask = np.ones(rec.shape, dtype=bool)
    _, gain, source = ps.calibrate_height(rec, ref, mask, gain_prior=2.0)
    assert source == "afm"
    assert gain == pytest.approx(0.4, abs=0.02)


def test_annulus_centroid_gain_uses_the_stored_radii():
    rc = ps.annulus_area_centroid_radius(3.0, 9.35)
    assert rc == pytest.approx((2.0 / 3.0) * (9.35 ** 3 - 3.0 ** 3) / (9.35 ** 2 - 3.0 ** 2))
    assert ps.geometric_height_gain(0.05, 3.0, 9.35, 2.8) == pytest.approx(0.05 * rc / 2.8)


def test_bow_warp_and_radius_on_a_sphere_cap():
    pitch = 0.1
    yy, xx = np.mgrid[0:201, 0:201] * pitch
    R_um = 5000.0
    z = -((xx - 10) ** 2 + (yy - 10) ** 2) / (2 * R_um)
    m = sm.measure(z, pitch)
    assert m["Rx_mm"] == pytest.approx(-5.0, rel=0.01)
    expected = 1000 * (0.9 * 10) ** 2 / (2 * R_um)
    assert m["bow_nm"] == pytest.approx(expected, rel=0.05)
    assert m["Sq_nm"] < 1e-6


def test_areal_roughness_of_white_noise():
    rng = np.random.default_rng(0)
    z = rng.normal(0, 0.01, (256, 256))
    r = sm.areal_roughness_nm(z, 0.05)
    assert r["Sq_nm"] == pytest.approx(10.0, rel=0.05)
    assert r["Sa_nm"] == pytest.approx(10.0 * np.sqrt(2 / np.pi), rel=0.05)
    assert abs(r["Ssk"]) < 0.1 and r["Sku"] == pytest.approx(3.0, abs=0.2)


@pytest.fixture(scope="module")
def ps_out(catalog):
    return ps.run_all(catalog)


@pytest.mark.data
def test_validation_uses_disjoint_spatial_blocks(ps_out):
    for ev in ps_out["samples"].values():
        for _, train, test in ps.spatial_folds(ev["valid"]):
            assert not (train & test).any()
            assert train.sum() > 1000 and test.sum() > 1000


@pytest.mark.data
def test_two_parameter_model_and_benchmarks_are_reported(ps_out):
    folds = ps_out["folds"]
    for sample in ("Brass", "Polymer"):
        methods = set(folds[folds["sample"] == sample]["method"])
        assert {ps.ANNULAR_METHOD, "BSD Frankot-Chellappa (2-parameter)", "Vendor BSD shape-from-shading (raw um)",
                "Vendor BSD shape-from-shading (2-parameter)", "Flat surface (baseline)"} <= methods
        for method in (ps.ANNULAR_METHOD, "BSD Frankot-Chellappa (2-parameter)"):
            assert len(folds[(folds["sample"] == sample) & (folds["method"] == method)]) == 4


@pytest.mark.data
def test_brass_bsd_height_tracks_afm_where_there_is_relief(ps_out):
    f = ps_out["folds"]
    lr = f[(f["sample"] == "Brass") & (f["method"] == ps.ANNULAR_METHOD) & f["fold"].str.contains("left")]
    assert (lr["pearson_r"] > 0.6).all()
    assert (lr["rmse_nm"] < lr["flat_rmse_nm"]).all()


@pytest.mark.data
def test_annular_height_matches_afm_at_least_as_well_as_the_vendor(ps_out):
    """Mean over the four spatial blocks, the same summary the vendor numbers use."""
    s = ps_out["summary"]
    for sample in ("Brass", "Polymer"):
        ours = s[(s["sample"] == sample) & (s["method"] == ps.ANNULAR_METHOD)].iloc[0]
        vendor = s[(s["sample"] == sample) & (s["method"] == "Vendor BSD shape-from-shading (2-parameter)")].iloc[0]
        assert ours["rmse_nm_mean"] <= vendor["rmse_nm_mean"]
        assert ours["pearson_r_mean"] >= vendor["pearson_r_mean"]
    verdicts = {v["sample"]: v for v in ps_out["verdicts"]}
    assert verdicts["Brass"]["verdict"].startswith("usable")
    assert verdicts["Polymer"]["verdict"].startswith("partial")
    for verdict in verdicts.values():
        assert verdict["height_claim"] == ps.HEIGHT_CLAIM
        assert "Wire" not in ps_out["samples"]


@pytest.mark.data
def test_frankot_chellappa_baseline_remains_worse_than_the_vendor(ps_out):
    s = ps_out["summary"]
    for sample in ("Brass", "Polymer"):
        old = s[(s["sample"] == sample) & (s["method"] == ps.FRANKOT_METHOD)]["rmse_nm_mean"].item()
        vendor = s[(s["sample"] == sample) & (s["method"] == "Vendor BSD shape-from-shading (2-parameter)")]["rmse_nm_mean"].item()
        assert vendor < old


@pytest.mark.data
def test_uncertainty_map_has_reasonable_coverage(ps_out):
    for v in ps_out["verdicts"]:
        assert 0.85 <= v["coverage_95"] <= 1.0
        assert v["median_sigma_z_nm"] > 0


@pytest.mark.data
def test_afm_retrace_sets_the_repeatability_ceiling(ps_out):
    s = ps_out["summary"]
    brass = s[s["sample"] == "Brass"].set_index("method")
    assert brass.loc["AFM retrace (instrument repeatability)", "rmse_nm_mean"] < brass.loc[
        "Vendor BSD shape-from-shading (2-parameter)", "rmse_nm_mean"]


@pytest.mark.data
def test_surface_metrology_runs_on_all_three_samples(catalog, ps_out):
    t = sm.run_all(catalog, ps_out["samples"])
    assert set(t["sample"]) == {"Brass", "Polymer", "Wire"}
    assert "Wire" not in ps_out["samples"]
    ours = t[t["source"].str.contains("annular")]
    assert set(ours["sample"]) == {"Brass", "Polymer"}
    assert np.isfinite(t[["bow_nm", "warp_pv_nm", "Sa_nm", "Sq_nm", "Sz_nm"]].to_numpy()).all()
    acquired = t[t["source"].str.contains("acquired")].iloc[0]
    assert abs(acquired["tilt_x_urad"]) > 1000
