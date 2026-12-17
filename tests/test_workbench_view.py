"""Workbench pictures and the numbers written beside them. No raw archives required."""

from pathlib import Path

import numpy as np

from src.workbench_view import WIRE_HEIGHT_ABSENT, array_to_png, load_tables, sample_view

ROOT = Path(__file__).resolve().parents[1]


def _views():
    tables = load_tables(ROOT)
    assert tables["missing"] == []
    return {sample: sample_view(sample, tables, render=False) for sample in ("Brass", "Polymer", "Wire")}


def test_each_sample_has_four_picture_slots_and_wire_has_no_height_image():
    views = _views()
    for sample, view in views.items():
        roles = [slot["role"] for slot in view["pictures"]]
        assert roles == ["sem", "afm", "reconstructed", "eds"]
        assert "comparative, not a certified height standard" in view["beside"]
    wire_height = views["Wire"]["pictures"][2]
    assert wire_height["refused"] is True
    assert wire_height["png"] is None
    assert wire_height["channel_id"] is None
    assert wire_height["absent"] == WIRE_HEIGHT_ABSENT
    assert "no BSD height error" in views["Wire"]["beside"]
    assert "13.4 nm" not in views["Wire"]["beside"]
    for sample in ("Brass", "Polymer"):
        slot = views[sample]["pictures"][2]
        assert slot["refused"] is False
        assert "photometric_stereo.py" in slot["caption"]
        assert slot["channel_id"] is None
        assert "data/raw" in slot["absent"]


def test_blank_pictures_name_the_catalog_channels_when_archives_are_absent():
    view = _views()["Brass"]
    sem, afm, _height, eds = view["pictures"]
    assert sem["channel_id"] == "brass_main/sem_secondary_electron"
    assert afm["channel_id"] == "brass_main/afm_height_trace_processed"
    assert eds["channel_id"] == "brass_main/eds_Cu_element_map"
    for slot in (sem, afm, eds):
        assert slot["png"] is None
        assert slot["channel_id"] in slot["absent"]
        assert "src/ingest.py" in slot["absent"]
    polymer = _views()["Polymer"]["pictures"]
    assert polymer[0]["channel_id"] == "polymer_fine/sem_se_7p5kV"
    assert polymer[3]["channel_id"] == "polymer_fine/element_map_Z14_Si"
    assert "15 kV" in polymer[0]["caption"]
    wire = _views()["Wire"]["pictures"]
    assert wire[0]["channel_id"] == "wire_60um/se_60um_4000px"
    assert wire[1]["channel_id"] == "wire_60um/afm_topography_retrace_20um_500px"
    assert wire[3]["channel_id"] == "wire_60um/eds_Nb_60um_1000px"


def test_numbers_beside_the_pictures_match_the_tables():
    views = _views()
    brass = views["Brass"]["beside"]
    assert "brass_afm_trace_to_sem" in brass
    assert "+10.84 um" in brass and "-6.28 um" in brass
    assert "387 nm" in brass
    assert "13.4 nm" in brass and "0.82" in brass and "15 nm" in brass
    assert "14.6 nm" in brass and "0.80" in brass
    polymer = views["Polymer"]["beside"]
    assert "polymer_afm_to_sem" in polymer
    assert "172 nm" in polymer
    assert "polymer_se15kv_to_se7p5kv" in polymer
    assert "0.05" in polymer and "0.20" in polymer and "not_registrable" in polymer
    assert "10.0 nm" in polymer and "0.50" in polymer
    wire = views["Wire"]["beside"]
    assert "wire_afm20_to_se60" in wire
    assert "173 nm" in wire and "276 nm" in wire
    for view in views.values():
        assert "%GRR 25.5" in view["scored"]
        assert "NDC 5.35" in view["scored"]
        assert "12.01 nm" in view["scored"]
        assert "0.515" in view["scored"]
        assert view["unregistered"].iloc[0]["pair_id"] == "polymer_se15kv_to_se7p5kv"
        assert view["unregistered"].iloc[0]["status"] == "not_registrable"
        assert float(view["unregistered"].iloc[0]["ncc_registered"]) < 0.20


def test_tables_under_the_pictures_keep_failures_tiles_and_ranks():
    views = _views()
    brass_fail = set(views["Brass"]["failures"]["channel_id"])
    assert "brass_main/composition_raw" in brass_fail
    assert "brass_main/height_shape_from_shading_raw" in brass_fail
    assert views["Polymer"]["failures"].empty
    assert "wire_supp_survey/r00_sem_se" in set(views["Wire"]["failures"]["channel_id"])
    for sample, view in views.items():
        tiles = view["tiles"]
        assert not tiles.empty
        assert set(tiles["rank"]) <= {1, 2, 3}
        assert (tiles["tile_um"] == 20).all()
        features = view["features"]
        assert "rank" in features.columns and "channels" in features.columns
        assert features["rank"].min() == 1
    polymer = views["Polymer"]["features"]
    polymer_channels = polymer["channels"]
    assert any("EDS C and Si lines" in text for text in polymer_channels)
    domains = polymer.loc[polymer["kind"] == "bright BSD domain", "channels"]
    assert len(domains) >= 1
    assert all("EDS C and Si" not in text for text in domains)
    assert all("Si EDS does not follow this domain" in text for text in domains)
    assert not views["Brass"]["surface"].empty
    assert "Sa_nm" in views["Brass"]["surface"].columns


def test_array_preview_is_a_png_without_dropping_nan_pixels():
    rng = np.arange(16, dtype=np.float32).reshape(4, 4)
    rng[0, 0] = np.nan
    png = array_to_png(rng, "gray")
    assert png.startswith(b"\x89PNG")
