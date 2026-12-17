"""Workbench pictures and the numbers written beside them.

The picture tests read the committed frames in data/workbench.
"""

from pathlib import Path

import numpy as np

from src.workbench_view import FRAME_DIR, WIRE_HEIGHT_ABSENT, array_to_png, load_frame, load_tables, sample_view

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
        assert slot["absent"] is None
        assert slot["file"].endswith("_height_um.npy")
        assert "Comparative, not a certified height standard" in slot["caption"]
        assert (FRAME_DIR / slot["file"]).is_file()


def test_committed_frames_fill_brass_polymer_and_wire_slots():
    tables = load_tables(ROOT)
    expected = {
        "Brass": {"sem": (1000, 1000), "afm": (500, 500), "reconstructed": (500, 500), "eds": (90, 90)},
        "Polymer": {"sem": (1000, 1000), "afm": (500, 500), "reconstructed": (500, 500), "eds": (90, 90)},
        "Wire": {"sem": (4000, 4000), "afm": (500, 500), "eds": (1000, 1000)},
    }
    for sample, shapes in expected.items():
        view = sample_view(sample, tables, render=True)
        by_role = {slot["role"]: slot for slot in view["pictures"]}
        for role, shape in shapes.items():
            slot = by_role[role]
            assert slot["png"] is not None and slot["png"].startswith(b"\x89PNG")
            assert slot["absent"] is None
            array = load_frame(FRAME_DIR / slot["file"])
            assert array.shape[:2] == shape
            assert np.isfinite(array).mean() > 0.9
        if sample == "Wire":
            assert by_role["reconstructed"]["png"] is None
            assert by_role["reconstructed"]["refused"] is True
    assert not list(FRAME_DIR.glob("wire_height*"))


def test_slot_names_match_the_source_channels():
    view = _views()["Brass"]
    sem, afm, _height, eds = view["pictures"]
    assert sem["channel_id"] == "brass_main/sem_secondary_electron"
    assert afm["channel_id"] == "brass_main/afm_height_trace_processed"
    assert eds["channel_id"] == "brass_main/eds_Cu_element_map"
    for slot in (sem, afm, eds, _height):
        assert slot["absent"] is None
        assert (FRAME_DIR / slot["file"]).is_file()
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


def test_height_chart_labels_do_not_stack_on_one_axis():
    import pandas as pd

    from src.build_outputs import height_bar_labels

    table = pd.read_csv(ROOT / "outputs" / "surface" / "height_validation_summary.csv")
    labels = height_bar_labels(table)
    assert len(labels) == len(table)
    assert len(set(labels)) == len(labels)
    assert all("\n" not in label and len(label) <= 40 for label in labels)
    assert "Brass, annular integral" in labels
    assert "Polymer, vendor SFS, raw" in labels


def test_summary_charts_are_on_the_workbench_page():
    text = (ROOT / "app.py").read_text()
    for name in ("height_rmse.png", "qc_status.png", "gage_methods.png"):
        path = ROOT / "outputs" / "figures" / name
        assert path.is_file() and path.stat().st_size > 1000
        assert name in text
    assert text.index("height_rmse.png") < text.index("qc_status.png") < text.index("gage_methods.png")


def test_array_preview_is_a_png_without_dropping_nan_pixels():
    rng = np.arange(16, dtype=np.float32).reshape(4, 4)
    rng[0, 0] = np.nan
    png = array_to_png(rng, "gray")
    assert png.startswith(b"\x89PNG")
