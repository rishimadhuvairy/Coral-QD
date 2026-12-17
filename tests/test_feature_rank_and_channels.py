"""Feature rank and per-conclusion channels. These checks use the saved tables."""

from pathlib import Path

import pandas as pd

from src.correlative_planner import apply_query, assign_ranks, channels_for_feature, feature_rank_key

ROOT = Path(__file__).resolve().parents[1]
FEATURES = ROOT / "outputs" / "planner" / "features.csv"
QUERY = ROOT / "outputs" / "planner" / "query_cu_rich_relief.csv"
REG = ROOT / "outputs" / "registration" / "registration_pairs.csv"


def _rows():
    frame = pd.read_csv(FEATURES)
    rows = frame.to_dict("records")
    for row in rows:
        if pd.isna(row["relief_nm"]):
            row["relief_nm"] = None
    return rows


def test_saved_feature_table_ranks_every_scene():
    rows = _rows()
    assert "rank" in pd.read_csv(FEATURES, nrows=0).columns
    assert len(rows) > len(pd.read_csv(QUERY))
    grouped = {}
    for row in rows:
        grouped.setdefault(row["scene"], []).append(row)
    assert set(grouped) == {"brass_main", "polymer_fine", "wire_60um", "wire_700um"}
    for scene_rows in grouped.values():
        assert sorted(int(row["rank"]) for row in scene_rows) == list(range(1, len(scene_rows) + 1))
        ordered = sorted(scene_rows, key=lambda row: int(row["rank"]))
        keys = [feature_rank_key(row) for row in ordered]
        assert keys == sorted(keys)
    brass = grouped["brass_main"]
    top = min(brass, key=lambda row: int(row["rank"]))
    assert top["kind"] == "dark object in SE"
    assert top["relief_nm"] == max(row["relief_nm"] for row in brass)


def test_polymer_domain_channels_match_the_topographic_conclusion():
    rows = _rows()
    domains = [row for row in rows if row["kind"] == "bright BSD domain"]
    assert len(domains) >= 1
    expected = (
        "BSD composition (experimental); Si EDS does not follow this domain (r = -0.08); "
        "outside the AFM scan"
    )
    for row in domains:
        assert row["channels"] == expected
        assert row["primary_contrast_mechanism"].startswith("topographic")
    polymer = [row for row in rows if row["scene"] == "polymer_fine"]
    assert len({row["channels"] for row in polymer}) > 1
    eds_rows = [row for row in polymer if row["kind"] == "EDS material class"]
    assert eds_rows
    assert all("EDS C and Si lines" in row["channels"] for row in eds_rows)
    assert all("FIRE" not in row["channels"] for row in polymer)


def test_channels_change_with_the_conclusion_and_do_not_invent_a_spectrum():
    brass_phase = {
        "scene": "brass_main",
        "kind": "EDS material class",
        "material": "Zn-rich brass phase (consistent with beta-prime brass)",
        "primary_contrast_mechanism": "chemical",
        "relief_nm": 38.7,
    }
    brass_topo = dict(brass_phase, primary_contrast_mechanism="chemical + topographic", relief_nm=156.5)
    assert "AFM height" not in channels_for_feature(brass_phase)
    assert channels_for_feature(brass_topo).endswith("AFM height")
    domain = {
        "scene": "polymer_fine",
        "kind": "bright BSD domain",
        "material": "Thin film over Si substrate (Si enriched)",
        "primary_contrast_mechanism": "topographic (BSD contrast; outside the AFM scan)",
        "relief_nm": None,
    }
    text = channels_for_feature(domain, polymer_si_r=-0.08)
    assert "EDS C and Si lines" not in text
    assert "Si EDS does not follow this domain (r = -0.08)" in text
    assert "15 kV" not in text
    assert "kV" not in text
    outside = {
        "scene": "wire_60um",
        "kind": "Nb-rich filament",
        "material": "Nb3Sn filament (Nb and Sn enriched)",
        "primary_contrast_mechanism": "chemical",
        "relief_nm": None,
    }
    covered = dict(outside, primary_contrast_mechanism="chemical + topographic", relief_nm=251.8)
    assert "AFM height" not in channels_for_feature(outside)
    assert "no 4Q-BSD" in channels_for_feature(outside)
    assert "AFM height on the nested 20 um field" in channels_for_feature(covered)


def test_rank_assignment_is_complete_for_a_small_scene():
    rows = [
        {"scene": "brass_main", "kind": "a", "material": "m", "confidence": 0.5, "area_um2": 10, "relief_nm": 10,
         "x_um": 0, "y_um": 0},
        {"scene": "brass_main", "kind": "b", "material": "m", "confidence": 0.9, "area_um2": 1, "relief_nm": None,
         "x_um": 1, "y_um": 1},
        {"scene": "polymer_fine", "kind": "c", "material": "m", "confidence": 0.2, "area_um2": 3, "relief_nm": 4,
         "x_um": 0, "y_um": 0},
    ]
    assign_ranks(rows)
    brass = [row for row in rows if row["scene"] == "brass_main"]
    assert sorted(row["rank"] for row in brass) == [1, 2]
    assert [row for row in brass if row["rank"] == 1][0]["kind"] == "a"
    assert [row for row in rows if row["scene"] == "polymer_fine"][0]["rank"] == 1


def test_every_nb3sn_row_cites_niobium_and_tin_maps():
    rows = _rows()
    nb = [row for row in rows if "Nb" in str(row["material"]) and "Sn" in str(row["material"])]
    assert len(nb) >= 11
    for row in nb:
        assert "EDS Nb and Sn maps" in row["channels"]
        assert channels_for_feature(row) == row["channels"]


def test_zinc_query_keeps_zn_rich_phases_and_drops_the_low_count_inclusion():
    rows = [
        {
            "material": "Zn-rich brass phase (consistent with beta-prime brass)",
            "relief_nm": 40.0,
            "confidence": 0.7,
            "area_um2": 10.0,
            "scene": "brass_main",
            "sample": "Brass",
        },
        {
            "material": "Inclusion: low Cu and Zn signal (non-brass particle or pit)",
            "relief_nm": 48.0,
            "confidence": 0.6,
            "area_um2": 21.5,
            "scene": "brass_main",
            "sample": "Brass",
        },
        {
            "material": "Cu-rich brass phase (consistent with alpha brass)",
            "relief_nm": 320.0,
            "confidence": 0.8,
            "area_um2": 15.0,
            "scene": "brass_main",
            "sample": "Brass",
        },
    ]
    hits = apply_query(rows, "zinc")
    assert hits
    assert all("zn-rich" in hit["material"].lower() for hit in hits)
    assert all("Inclusion" not in hit["material"] for hit in hits)
    cu_hits = apply_query(
        rows,
        "Find Cu-rich regions with notable surface relief and recommend where to measure roughness",
    )
    assert any("Cu-rich" in hit["material"] for hit in cu_hits)


def test_polymer_15kv_pair_stays_unregistered():
    reg = pd.read_csv(REG).set_index("pair_id").loc["polymer_se15kv_to_se7p5kv"]
    assert reg["status"] == "not_registrable"
    assert float(reg["ncc_registered"]) < 0.20
