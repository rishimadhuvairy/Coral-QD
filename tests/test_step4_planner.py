"""Step 4: EDS classes, feature table, contrast, and 20 um next-scan ranking."""

import pytest

from src import correlative_planner as planner
from src import eds_classifier as eds

pytestmark = pytest.mark.data


@pytest.fixture(scope="module")
def built(catalog):
    return planner.run_all(catalog)


def test_eds_classification_is_supported_where_the_chemistry_differs(built):
    summary = {r["field_id"]: r for r in built["eds"]["summary"]}
    assert summary["brass_eds_40um"]["eds_supported_split"]
    assert summary["wire_eds_60um"]["eds_supported_split"]
    assert summary["polymer_eds_40um"]["eds_supported_split"]
    classes = built["eds"]["results"]["brass_eds_40um"].classes
    ratios = {c["material"]: c["net_ratio_Cu_over_CuZn"] for c in classes}
    cu = next(v for k, v in ratios.items() if k.startswith("Cu-rich"))
    zn = next(v for k, v in ratios.items() if k.startswith("Zn-rich"))
    assert cu > zn
    assert any(c["material"].startswith("Inclusion") for c in classes)
    assert built["eds"]["polymer_si_domain_r"] == pytest.approx(0, abs=0.3)


def test_features_and_tiles_exist_for_every_sample_including_wire_without_bsd(built):
    scenes = {r["scene"] for r in built["features"]}
    assert {"brass_main", "polymer_fine", "wire_60um", "wire_700um"} <= scenes
    wire = [r for r in built["features"] if r["sample"] == "Wire"]
    assert wire and all("no 4Q-BSD" in r["channels"] for r in wire)
    for scene in scenes:
        tiles = [t for t in built["tiles"] if t["scene"] == scene]
        assert tiles and all(t["tile_um"] == 20 for t in tiles)
        assert [t["rank"] for t in tiles] == list(range(1, len(tiles) + 1))


def test_every_feature_has_a_mechanism_evidence_and_confidence(built):
    for row in built["features"]:
        assert row["primary_contrast_mechanism"]
        assert row["channels"]
        assert 0 < row["confidence"] <= 1
        assert "nN" not in row["channels"]


def test_brass_inclusion_has_real_relief(built):
    dark = [r for r in built["features"] if r["scene"] == "brass_main" and r["kind"] == "dark object in SE"]
    assert dark
    assert dark[0]["relief_nm"] > 50


def test_query_finds_cu_rich_brass(built):
    hits = built["query_hits"]
    assert hits
    assert all("cu" in h["material"].lower() for h in hits)
    assert any(h["sample"] == "Brass" and "cu-rich" in h["material"].lower() for h in hits)
    assert all(h["relief_nm"] is not None for h in hits)


def test_fire_stays_uncalibrated(built):
    poly = [r for r in built["features"] if r["sample"] == "Polymer" and "mechanical" in r["primary_contrast_mechanism"]]
    assert all("uncalibrated" in r["primary_contrast_mechanism"] for r in poly)


def test_classifier_names_are_stable():
    assert eds._name_class("Brass", {"Cu": 1.2, "Zn": -0.8}, 0.1, "Cu") .startswith("Cu-rich")
    assert "uncalibrated" not in eds._name_class("Wire", {"Nb": 0.7, "Sn": 0.9, "Cu": -1}, 0.2, "Nb")
