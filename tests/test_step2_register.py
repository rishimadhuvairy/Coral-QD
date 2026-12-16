"""Step 2: registration on the real files. Uses one shared run of the registration plan."""

import numpy as np
import pytest

from src import ingest, register

pytestmark = pytest.mark.data


@pytest.fixture(scope="module")
def reg(catalog, tmp_path_factory):
    return register.run_all(catalog, out_dir=tmp_path_factory.mktemp("registration"))


def test_every_pair_reports_offset_in_um_and_uncertainty_in_nm(reg):
    assert set(reg["pairs"]) == {p.pair_id for p in register.PAIRS}
    for res in reg["pairs"].values():
        assert np.isfinite(res.stage_offset_um).all()
        assert np.isfinite(res.sigma_nm).all() and min(res.sigma_nm) > 0
        assert res.status in {"registered", "registered_pcc_only", "low_confidence", "not_registrable"}


def test_brass_afm_stage_offset_is_measured_and_cross_checked(reg):
    afm = reg["pairs"]["brass_afm_trace_to_sem"]
    se = reg["pairs"]["brass_afm_trace_to_se"]
    assert afm.status == "registered" and afm.ncc_registered > 0.85
    assert afm.ncc_registered > afm.ncc_at_prior + 0.5
    assert afm.stage_offset_um[0] == pytest.approx(10.84, abs=0.3)
    assert afm.stage_offset_um[1] == pytest.approx(-6.28, abs=0.3)
    assert afm.sigma_total_nm < 500
    closure = next(c for c in reg["closure"] if c["loop"].startswith("brass"))
    assert closure["closure_nm"] < closure["combined_sigma_nm"]
    assert np.hypot(*np.subtract(afm.stage_offset_um, se.stage_offset_um)) < 0.3


def test_vendor_feature_anchor_has_a_measurable_residual(reg):
    check = reg["pairs"]["brass_vendor_aligned_afm_check"]
    assert check.ncc_registered > 0.85
    assert 2.0 < np.hypot(*check.stage_offset_um) < 3.2
    # The halves do not share one translation. Dropping every shift above 5 px
    # left a 42 nm uncertainty that did not cover that disagreement.
    assert len(check.block_shifts_px) >= 2
    assert check.sigma_total_nm > 150


def test_landmark_check_agrees_with_registration(reg):
    for row in reg["landmarks"]:
        assert row["disagreement_um"] < 2.0, row


def test_wire_triangle_closes_within_uncertainty(reg):
    loop = next(c for c in reg["closure"] if c["loop"].startswith("wire"))
    assert loop["closure_nm"] < loop["combined_sigma_nm"]


def test_wire_60um_afm_export_is_the_20um_scan(reg, qc_results):
    ws = reg["wire_scale"]
    assert ws["duplicate_ncc_20um_vs_60um_export"] > 0.95
    assert ws["supported_width_um"] == 20.0
    assert ws["supported_ncc"] > 0.6 > ws["nominal_60um_ncc"] * 2
    assert ws["mislabeled_channel"] == "wire_60um/afm_topography_retrace_60um_500px"
    flagged = [r for r in qc_results if any("rule 10" in s for s in r.reasons)]
    assert {r.channel_id for r in flagged} == {"wire_60um/afm_topography_retrace_60um_500px",
                                               "wire_60um/afm_topography_retrace_20um_500px"}


def test_low_contrast_pair_is_reported_not_forced(reg):
    res = reg["pairs"]["polymer_se15kv_to_se7p5kv"]
    assert res.status == "not_registrable"
    assert res.sigma_total_nm > 1000


def test_trace_retrace_lateral_offset_is_sub_pixel_resolved(reg):
    rows = {(r["scene"], r["trace"]): r for r in reg["trace_retrace"]}
    brass = rows[("brass_main", "afm_height_trace_processed")]
    assert brass["ncc"] > 0.9
    assert 100 < brass["dx_nm"] < 300
    assert brass["sigma_x_nm"] < brass["pixel_nm"]


def test_warp_to_fixed_puts_afm_on_sem_grid(catalog, reg):
    sem = ingest.find(catalog, "brass_main", "height_shape_from_shading_processed")
    afm = ingest.find(catalog, "brass_main", "afm_height_trace_processed")
    warped = register.warp_to_fixed(reg["pairs"]["brass_afm_trace_to_sem"], sem, afm)
    assert warped.shape == tuple(sem.shape_yx)
    ok = np.isfinite(warped) & np.isfinite(sem.load())
    assert ok.mean() > 0.5
    from scipy import ndimage
    a = warped[ok] - ndimage.gaussian_filter(np.nan_to_num(warped), 100)[ok]
    b = sem.load()[ok] - ndimage.gaussian_filter(np.nan_to_num(sem.load()), 100)[ok]
    assert np.corrcoef(a, b)[0, 1] > 0.7
