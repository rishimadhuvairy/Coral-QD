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
        assert {"BSD Frankot-Chellappa (2-parameter)", "Vendor BSD shape-from-shading (raw um)",
                "Vendor BSD shape-from-shading (2-parameter)", "Flat surface (baseline)"} <= methods
        assert len(folds[(folds["sample"] == sample) & (folds["method"].str.startswith("BSD"))]) == 4


@pytest.mark.data
def test_brass_bsd_height_tracks_afm_where_there_is_relief(ps_out):
    f = ps_out["folds"]
    lr = f[(f["sample"] == "Brass") & f["method"].str.startswith("BSD") & f["fold"].str.contains("left")]
    assert (lr["pearson_r"] > 0.6).all()
    assert (lr["rmse_nm"] < lr["flat_rmse_nm"]).all()


@pytest.mark.data
def test_vendor_sfs_beats_our_reconstruction_and_verdict_is_honest(ps_out):
    s = ps_out["summary"]
    for sample in ("Brass", "Polymer"):
        ours = s[(s["sample"] == sample) & s["method"].str.startswith("BSD")]["rmse_nm_mean"].item()
        vendor = s[(s["sample"] == sample) & (s["method"] == "Vendor BSD shape-from-shading (2-parameter)")]["rmse_nm_mean"].item()
        assert vendor < ours
    verdicts = {v["sample"]: v["verdict"] for v in ps_out["verdicts"]}
    assert verdicts["Polymer"].startswith("not reliable")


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
    assert np.isfinite(t[["bow_nm", "warp_pv_nm", "Sa_nm", "Sq_nm", "Sz_nm"]].to_numpy()).all()
    acquired = t[t["source"].str.contains("acquired")].iloc[0]
    assert abs(acquired["tilt_x_urad"]) > 1000
