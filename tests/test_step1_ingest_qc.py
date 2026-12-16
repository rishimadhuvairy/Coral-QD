"""Step 1 exit gate: every channel of all four archives loads and gets a QC status."""

import json

import numpy as np
import pytest

from src import ingest, qc_checker

pytestmark = pytest.mark.data


def test_all_four_archives_and_three_samples_load(catalog):
    assert len(catalog) == 111
    assert {ch.package for ch in catalog} == set(ingest.PACKAGES)
    assert {ch.sample for ch in catalog} == {"Brass", "Polymer", "Wire"}


def test_all_four_sidecar_schemas_are_seen(catalog):
    schemas = {ch.schema_name for ch in catalog}
    assert {"brass", "polymer", "wire", "supplement", "derived"} <= schemas
    by_sample = {(ch.sample, ch.schema_name) for ch in catalog if ch.schema_name != "derived"}
    assert ("Brass", "brass") in by_sample
    assert ("Polymer", "polymer") in by_sample
    assert ("Wire", "wire") in by_sample
    assert ("Wire", "supplement") in by_sample


def test_every_channel_is_physically_calibrated(catalog):
    for ch in catalog:
        assert ch.um_per_px_x and ch.um_per_px_x > 0, ch.channel_id
        assert ch.um_per_px_y and ch.um_per_px_y > 0, ch.channel_id
        assert ch.units in {"um", "a.u.", "relative", "nN/um", "nN", "rad", "mask"}, (ch.channel_id, ch.units)


def test_arrays_match_declared_shape_and_stay_float32(catalog):
    for ch in catalog:
        arr = ch.load()
        assert arr.shape == tuple(ch.shape_yx), ch.channel_id
        assert arr.dtype == np.float32


def test_heights_are_micrometres_without_rescaling(catalog):
    afm = ingest.find(catalog, "brass_main", "afm_height_trace_acquired")
    meta = json.loads(open(afm.sidecar_path).read())
    lo, hi = meta["dataset_attributes"]["IMAGE_MINMAXRANGE"]
    arr = afm.load()
    assert afm.units == "um" and afm.is_height
    assert np.nanmin(arr) == pytest.approx(lo, rel=1e-6)
    assert np.nanmax(arr) == pytest.approx(hi, rel=1e-6)


def test_pixel_pitch_convention_reproduces_vendor_scale_ratio(catalog):
    """um_per_px = span/(n-1) reproduces cross_modal_registration.json to 1e-6."""
    sem = ingest.find(catalog, "brass_main", "sem_secondary_electron")
    afm = ingest.find(catalog, "brass_main", "afm_height_trace_acquired")
    reg_path = ingest.package_dir("FusionScope_Hackathon_Brass_Dataset_20261202") / "data/Brass/metadata/cross_modal_registration.json"
    reg = json.loads(reg_path.read_text())["afm_to_sem"]
    assert afm.um_per_px_x / sem.um_per_px_x == pytest.approx(reg["native_pixel_scale_ratio_sem_per_afm_x"], rel=1e-6)
    assert afm.um_per_px_y / sem.um_per_px_y == pytest.approx(reg["native_pixel_scale_ratio_sem_per_afm_y"], rel=1e-6)
    assert 100 * (afm.pixel_aspect - 1) == pytest.approx(0.283, abs=0.002)


def test_scan_scales_per_sample(catalog):
    widths = {}
    for ch in catalog:
        widths.setdefault(ch.scene, set()).add(round(ch.width_um, 1))
    assert {27.9, 24.0, 40.0} <= widths["brass_main"]
    assert {40.0, 22.0} <= widths["polymer_fine"]
    assert {60.0, 20.0} <= widths["wire_60um"]
    assert 700.0 in widths["wire_700um"]
    assert 200.0 in widths["wire_supp_200um"]


def test_wire_has_no_bsd_and_200um_field_only_in_supplement(catalog):
    wire = [ch for ch in catalog if ch.sample == "Wire"]
    assert not any(ch.modality.startswith("BSD") for ch in wire)
    supp = {ch.package for ch in wire if round(ch.width_um) == 200}
    assert supp == {"Wire_EDS_Supplement_20261215"}


def test_every_channel_gets_exactly_one_status(qc_results, catalog):
    assert len(qc_results) == len(catalog)
    assert {r.status for r in qc_results} <= set(qc_checker.STATUS_ORDER)


def test_polymer_fire_is_quarantined_from_both_metadata_sources(qc_results):
    flags = qc_checker.deflection_calibration_flags()
    assert flags == {"package_qc": False, "experiment_metadata": False}
    by_id = {r.channel_id: r for r in qc_results}
    fire = [r for r in qc_results if r.modality in qc_checker.DEFLECTION_DERIVED]
    assert len(fire) == 10
    assert all(r.status == "QUARANTINE" and not r.quantitative for r in fire)
    topo = by_id["polymer_fine/fire_topography_trace"]
    assert topo.status != "QUARANTINE"
    non_fire = [r for r in qc_results if r.sample == "Polymer" and r.modality not in qc_checker.DEFLECTION_DERIVED]
    assert not any(r.status == "QUARANTINE" for r in non_fire)


def test_empty_vendor_raw_reconstructions_fail(qc_results):
    by_id = {r.channel_id: r for r in qc_results}
    assert by_id["brass_main/composition_raw"].status == "FAIL"
    assert by_id["brass_main/height_shape_from_shading_raw"].status == "FAIL"
    assert by_id["brass_main/height_shape_from_shading_processed"].status in {"PASS", "WARN"}


def test_known_metadata_defects_are_flagged(qc_results):
    by_id = {r.channel_id: r for r in qc_results}
    assert by_id["wire_700um/se_700um_1000px"].aspect_anisotropy_pct == pytest.approx(3.65, abs=0.01)
    assert by_id["wire_supp_200um/r03_eds_Nb"].partial_frame


def test_package_findings():
    findings = qc_checker.package_checks()
    status = {(f.package, f.check): f.status for f in findings}
    assert status[("Wire_EDS_Supplement_20261215", "vendor_sha256_manifest")] == "PASS"
    for pkg in ("FusionScope_Hackathon_Brass_Dataset_20261202", "FusionScope_Hackathon_Polymer_Dataset_20261202"):
        assert status[(pkg, "vendor_sha256_manifest")] == "WARN"
        assert status[(pkg, "starter_notebook_path")] == "WARN"


def test_committed_file_checksums_match_real_files():
    result = qc_checker.verify_file_checksums()
    assert not result["mismatch"] and not result["missing"]
    assert len(result["ok"]) == 244
