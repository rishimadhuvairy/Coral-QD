"""Feature table, contrast attribution, and the next 20 x 20 um scan.

One plan per scene, using whatever channels that scene actually has. Wire has no
4-quadrant BSD, and that path runs on SE + EDS + AFM. Polymer FIRE stiffness is
used only as a relative mechanical hint and is labelled uncalibrated.

A feature is either an EDS material class or a connected region in the survey
image (the dark inclusion on brass, a polymer domain, an Nb filament). Each row
carries area, AFM relief where the scan covers it, the EDS class, the channels
that support that conclusion, a contrast mechanism, a confidence, and a rank
inside its scene.

Candidate 20 x 20 um tiles are scored by what a slow scan there would add:
local image contrast and EDS class mixture, reduced where an AFM scan already
covers the tile. Tiles are ranked by that score.

    python -m src.correlative_planner
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import ndimage
from skimage.measure import label, regionprops

from src import eds_classifier, ingest, register

TILE_UM = 20.0
MIN_AREA_UM2 = {"Brass": 1.0, "Polymer": 2.0, "Wire": 0.3}
MAX_REGIONS = 12
RELIEF_NM = 40.0
CHEM_Z = 0.8


def _grid(extent, pitch):
    x0, x1, y0, y1 = extent
    xs = np.arange(x0, x1, pitch)
    ys = np.arange(y0, y1, pitch)
    return xs, ys


def sample_at(ch, x_um, y_um, arr=None, shift_um=(0.0, 0.0)):
    """Bilinear sample. ``shift_um`` is the registration correction added to the channel origin."""
    arr = ch.load() if arr is None else arr
    filled = np.where(np.isfinite(arr), arr, np.nanmedian(arr) if np.isfinite(arr).any() else 0)
    c = (x_um - ch.x_start_um - shift_um[0]) / ch.um_per_px_x
    r = (y_um - ch.y_start_um - shift_um[1]) / ch.um_per_px_y
    out = ndimage.map_coordinates(filled.astype(np.float64), [r, c], order=1, mode="constant", cval=np.nan)
    inside = (c >= 0) & (c <= arr.shape[1] - 1) & (r >= 0) & (r <= arr.shape[0] - 1)
    out[~inside] = np.nan
    return out


def sample_labels(result: eds_classifier.EdsResult, x_um, y_um):
    x0, x1, y0, y1 = result.extent_um
    c = (x_um - x0) / result.pitch_um
    r = (y_um - y0) / result.pitch_um
    lab = ndimage.map_coordinates(result.labels.astype(float), [r, c], order=0, mode="constant", cval=-1)
    post = ndimage.map_coordinates(result.posterior_max, [r, c], order=1, mode="constant", cval=np.nan)
    inside = (c >= 0) & (c <= result.labels.shape[1] - 1) & (r >= 0) & (r <= result.labels.shape[0] - 1)
    lab = lab.astype(int)
    lab[~inside] = -1
    return lab, post


def mechanism(relief_nm, chem_z, mechanical_z=None) -> str:
    parts = []
    if chem_z is not None and abs(chem_z) >= CHEM_Z:
        parts.append("chemical")
    if relief_nm is not None and relief_nm >= RELIEF_NM:
        parts.append("topographic")
    if mechanical_z is not None and abs(mechanical_z) >= CHEM_Z:
        parts.append("mechanical (FIRE, uncalibrated)")
    return " + ".join(parts) if parts else "no single contrast dominates"


def confidence(posterior, relief_coverage, sigma_nm) -> float:
    terms = [0.5]
    if posterior is not None and np.isfinite(posterior):
        terms.append(float(posterior))
    if relief_coverage is not None:
        terms.append(float(np.clip(relief_coverage, 0, 1)))
    if sigma_nm is not None and np.isfinite(sigma_nm):
        terms.append(float(np.clip(1 - sigma_nm / 1000, 0.2, 1)))
    return round(float(np.mean(terms)), 3)


def finite_number(value):
    """Return a float, or None when the cell is missing."""
    if value is None or value == "":
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return number


def feature_rank_key(row: dict) -> tuple:
    """Sort key for one scene. Lower is rank 1.

    A measured AFM relief comes first, largest relief first, because that height
    range is already evidence on the feature. Confidence is next, then area.
    Kind, material, and position only break remaining ties. A missing relief is
    not treated as zero height.
    """
    relief = finite_number(row.get("relief_nm"))
    return (
        0 if relief is not None else 1,
        -(relief if relief is not None else 0.0),
        -float(row["confidence"]),
        -float(row["area_um2"]),
        str(row.get("kind", "")),
        str(row.get("material", "")),
        float(finite_number(row.get("x_um")) or 0.0),
        float(finite_number(row.get("y_um")) or 0.0),
    )


def _eds_phrase(scene: str, kind: str, material: str) -> str:
    """EDS lines that support this material call. No extra spectrum is added."""
    if scene == "brass_main":
        return "EDS Cu and Zn lines"
    if scene == "polymer_fine":
        return "EDS C and Si lines"
    text = material or ""
    if kind == "Nb-rich filament" or ("Nb" in text and "Sn" in text):
        return "EDS Nb and Sn maps" if "Sn" in text else "EDS Nb map"
    if kind == "Cu-rich region in the overview" or text.startswith("Cu"):
        return "EDS Cu map"
    if "Ta" in text:
        return "EDS Ta map"
    if "Al, Si" in text or "filler" in text:
        return "EDS Al and Si maps"
    if "(C, O)" in text or "Mounting resin" in text:
        return "EDS C and O maps"
    if "N-rich" in text:
        return "EDS N map"
    if "Sn" in text:
        return "EDS Sn map"
    if scene == "wire_60um":
        return "EDS Cu, Nb, Sn, Ta maps"
    return "EDS C, N, O, Al, Si, Cu, Nb, Sn maps"


def channels_for_feature(row: dict, polymer_si_r: float = -0.08) -> str:
    """Channels that support this row's conclusion, not the whole scene.

    A polymer bright-BSD domain is topographic and outside the AFM scan. Silicon
    EDS does not follow those domains, so those rows do not list the C and Si
    lines. AFM height is listed only where a relief was measured. Wire always
    records that the dataset has no four-quadrant BSD.
    """
    scene = row["scene"]
    kind = row["kind"]
    material = row.get("material") or ""
    mechanism_text = row.get("primary_contrast_mechanism") or ""
    relief = finite_number(row.get("relief_nm"))
    polymer_domain = scene == "polymer_fine" and kind == "bright BSD domain"
    chemical = "chemical" in mechanism_text
    topographic = "topographic" in mechanism_text
    mechanical = "mechanical" in mechanism_text
    parts: list[str] = []

    if kind == "dark object in SE":
        parts.append("SE")
    elif kind == "bright BSD domain":
        parts.append("BSD composition (experimental)" if scene == "polymer_fine" else "BSD composition")
    elif kind == "Nb-rich filament":
        parts.append(_eds_phrase(scene, kind, material))
    elif kind == "Cu-rich region in the overview":
        parts.append("EDS Cu map")

    if "Nb" in material and "Sn" in material and "EDS Nb and Sn maps" not in parts:
        parts.append("EDS Nb and Sn maps")

    if kind == "EDS material class" or (chemical and not polymer_domain):
        phrase = _eds_phrase(scene, kind, material)
        if phrase not in parts:
            parts.append(phrase)
    if scene == "brass_main" and chemical and "BSD composition" not in parts:
        parts.append("BSD composition")
    if topographic and relief is not None:
        if scene == "wire_60um":
            parts.append("AFM height on the nested 20 um field")
        elif scene != "wire_700um":
            parts.append("AFM height")
    if mechanical:
        parts.append("FIRE stiffness uncalibrated")
    if polymer_domain:
        parts.append(f"Si EDS does not follow this domain (r = {float(polymer_si_r):.2f})")
        parts.append("outside the AFM scan")
    elif relief is None and scene in {"brass_main", "polymer_fine"}:
        parts.append("outside the AFM scan")
    elif relief is None and scene == "wire_60um":
        parts.append("outside the nested AFM field")
    if scene == "wire_700um":
        parts.append("no AFM in this field")
    if scene.startswith("wire"):
        parts.append("no 4Q-BSD in this dataset")

    seen: list[str] = []
    for part in parts:
        if part not in seen:
            seen.append(part)
    return "; ".join(seen)


FEATURE_COLUMNS = [
    "scene", "sample", "rank", "kind", "material", "area_um2", "x_um", "y_um", "relief_nm",
    "afm_coverage", "primary_contrast_mechanism", "channels", "confidence", "eds_posterior",
]


def _region_rows(scene, sample, kind, lab, xs, ys, relief, class_lab, class_names, posterior,
                 chem_map, mech_map, sigma_nm, polymer_si_r):
    rows = []
    pitch = xs[1] - xs[0]
    for prop in sorted(regionprops(lab), key=lambda p: -p.area)[:MAX_REGIONS]:
        if prop.area * pitch ** 2 < MIN_AREA_UM2[sample]:
            continue
        m = lab == prop.label
        rel = relief[m]
        rel = rel[np.isfinite(rel)]
        relief_nm = 1000 * float(np.percentile(rel, 95) - np.percentile(rel, 5)) if rel.size > 10 else None
        coverage = float(np.isfinite(relief[m]).mean())
        cls = class_lab[m]
        cls = cls[cls >= 0]
        material, post = "no EDS coverage", None
        if cls.size:
            c = int(np.bincount(cls).argmax())
            material = class_names.get(c, f"class {c}")
            post = float(np.nanmedian(posterior[m]))
        def _med(arr):
            if arr is None:
                return None
            v = arr[m]
            v = v[np.isfinite(v)]
            return float(np.median(v)) if v.size else None

        chem = _med(chem_map)
        mech = _med(mech_map)
        if kind == "EDS material class" and m.mean() < 0.8:
            chem = 1.0 if chem is None else float(np.sign(chem) * max(abs(chem), 1.0))
        cy, cx = prop.centroid
        row = {
            "scene": scene, "sample": sample, "kind": kind, "material": material,
            "area_um2": round(prop.area * pitch ** 2, 3),
            "x_um": round(xs[int(min(cx, len(xs) - 1))], 2), "y_um": round(ys[int(min(cy, len(ys) - 1))], 2),
            "relief_nm": None if relief_nm is None else round(relief_nm, 1),
            "afm_coverage": round(coverage, 2),
            "primary_contrast_mechanism": (
                "topographic (BSD contrast; outside the AFM scan)" if relief_nm is None and "BSD" in kind
                else mechanism(relief_nm, chem, mech)),
            "confidence": confidence(post, coverage, sigma_nm),
            "eds_posterior": None if post is None else round(post, 3),
        }
        row["channels"] = channels_for_feature(row, polymer_si_r=polymer_si_r)
        rows.append(row)
    return rows


def _class_names(result: eds_classifier.EdsResult) -> dict[int, str]:
    return {c["class"]: c["material"] for c in result.classes}


def plan_scene(scene: str, catalog, eds, regs, polymer_si_r: float = -0.08) -> dict:
    """Features and ranked 20 um tiles for one scene."""
    cfg = SCENES[scene]
    survey = ingest.find(catalog, *cfg["survey"])
    extent = survey.extent_um()
    span = max(survey.width_um, survey.height_um)
    pitch = max(survey.um_per_px_x * 4, span / 300)
    xs, ys = _grid(extent, pitch)
    xx, yy = np.meshgrid(xs, ys)

    survey_img = sample_at(survey, xx, yy)
    afm_ch = ingest.find(catalog, *cfg["afm"]) if cfg.get("afm") else None
    shift = regs[cfg["afm_pair"]].stage_offset_um if afm_ch is not None else (0.0, 0.0)
    sigma = regs[cfg["afm_pair"]].sigma_total_nm if afm_ch is not None else None
    relief = sample_at(afm_ch, xx, yy, shift_um=shift) if afm_ch is not None else np.full(xx.shape, np.nan)

    eds_res = eds["results"][cfg["eds"]]
    class_lab, posterior = sample_labels(eds_res, xx, yy)
    names = _class_names(eds_res)
    chem = None
    if cfg.get("chem_channel"):
        chem_ch = ingest.find(catalog, *cfg["chem_channel"])
        chem = sample_at(chem_ch, xx, yy)
        finite = np.isfinite(chem)
        if finite.any():
            chem = (chem - np.nanmean(chem)) / (np.nanstd(chem) + 1e-9)
    mech = None
    if cfg.get("mechanical"):
        mech_ch = ingest.find(catalog, *cfg["mechanical"])
        mech = sample_at(mech_ch, xx, yy)
        finite = np.isfinite(mech)
        if finite.any():
            mech = (mech - np.nanmean(mech)) / (np.nanstd(mech) + 1e-9)

    rows = []
    for c, name in names.items():
        m = class_lab == c
        if m.sum() < 5:
            continue
        lab = np.zeros_like(class_lab)
        lab[m] = 1
        rows += _region_rows(scene, cfg["sample"], "EDS material class", lab, xs, ys, relief, class_lab,
                             names, posterior, chem, mech, sigma, polymer_si_r)
    contrast = sample_at(ingest.find(catalog, *cfg["segment"]), xx, yy)
    contrast = np.where(np.isfinite(contrast), contrast, np.nanmedian(contrast))
    contrast = ndimage.gaussian_filter(contrast, 1.0)
    level = np.percentile(contrast, cfg["segment_percentile"])
    mask = contrast < level if cfg["segment_dark"] else contrast > level
    mask = ndimage.binary_opening(mask, iterations=1)
    rows += _region_rows(scene, cfg["sample"], cfg["segment_kind"], label(mask), xs, ys, relief, class_lab,
                         names, posterior, chem, mech, sigma, polymer_si_r)

    tiles = rank_tiles(xs, ys, survey_img, class_lab, relief, scene, cfg["sample"])
    return {"features": rows, "tiles": tiles}


def rank_tiles(xs, ys, image, class_lab, relief, scene, sample) -> list[dict]:
    x0, x1, y0, y1 = xs[0], xs[-1], ys[0], ys[-1]
    step = TILE_UM if (x1 - x0) > 200 else TILE_UM / 2
    contrast = np.abs(ndimage.sobel(np.nan_to_num(image)))
    contrast /= contrast.max() + 1e-9
    mixed = np.zeros(image.shape)
    for c in np.unique(class_lab):
        if c < 0:
            continue
        m = class_lab == c
        border = m & ~ndimage.binary_erosion(m, iterations=1)
        mixed[border] = 1.0
    covered = np.isfinite(relief).astype(float)
    tiles = []
    y = y0
    while y + TILE_UM <= y1 + step:
        x = x0
        while x + TILE_UM <= x1 + step:
            sel = (xs[None, :] >= x) & (xs[None, :] < x + TILE_UM) & (ys[:, None] >= y) & (ys[:, None] < y + TILE_UM)
            if sel.sum() < 4:
                x += step
                continue
            cov = float(covered[sel].mean())
            score = float(contrast[sel].mean() + mixed[sel].mean()) * (1 - 0.7 * cov)
            reason = []
            if mixed[sel].mean() > 0.05:
                reason.append("EDS class boundary")
            if contrast[sel].mean() > np.median(contrast):
                reason.append("high image contrast")
            if cov > 0.8:
                reason.append("already covered by AFM")
            elif cov > 0:
                reason.append(f"AFM covers {cov:.0%}")
            else:
                reason.append("no AFM here yet")
            tiles.append({"scene": scene, "sample": sample, "tile_um": TILE_UM, "x_um": round(x, 2),
                          "y_um": round(y, 2), "score": round(score, 4), "afm_coverage": round(cov, 2),
                          "reason": "; ".join(reason)})
            x += step
        y += step
    tiles.sort(key=lambda t: -t["score"])
    for rank, t in enumerate(tiles, start=1):
        t["rank"] = rank
    return tiles


def apply_query(features: list[dict], text: str) -> list[dict]:
    """Deterministic reading of a request such as 'Cu-rich regions with high relief'."""
    t = text.lower()
    rows = list(features)
    tokens = set(t.replace("-", " ").split())
    if "zinc" in tokens or "zn" in tokens:
        rows = [r for r in rows if "zn-rich" in r["material"].lower()]
    else:
        for word, needle in (("cu", "cu"), ("nb", "nb"), ("tin", "sn"), ("sn", "sn")):
            if word in t:
                rows = [r for r in rows if needle in r["material"].lower()]
    if "relief" in t or "rough" in t:
        have = [r["relief_nm"] for r in rows if r["relief_nm"] is not None]
        if have:
            cut = float(np.median(have))
            rows = [r for r in rows if r["relief_nm"] is not None and r["relief_nm"] >= cut]
    rows.sort(key=lambda r: (-(r["relief_nm"] or 0), -r["area_um2"]))
    return rows


SCENES = {
    "brass_main": {
        "sample": "Brass", "survey": ("brass_main", "sem_secondary_electron"),
        "afm": ("brass_main", "afm_height_trace_processed"), "afm_pair": "brass_afm_trace_to_sem",
        "eds": "brass_eds_40um", "chem_channel": ("brass_main", "composition_processed"),
        "segment": ("brass_main", "sem_secondary_electron"), "segment_dark": True, "segment_percentile": 3,
        "segment_kind": "dark object in SE",
    },
    "polymer_fine": {
        "sample": "Polymer", "survey": ("polymer_fine", "bsd_composition"),
        "afm": ("polymer_fine", "afm_topography_trace_processed"), "afm_pair": "polymer_afm_to_sem",
        "eds": "polymer_eds_40um", "mechanical": ("polymer_fine", "fire_stiffness_trace"),
        "segment": ("polymer_fine", "bsd_composition"), "segment_dark": False, "segment_percentile": 90,
        "segment_kind": "bright BSD domain",
    },
    "wire_60um": {
        "sample": "Wire", "survey": ("wire_60um", "se_60um_4000px"),
        "afm": ("wire_60um", "afm_topography_retrace_20um_500px"), "afm_pair": "wire_afm20_to_se60",
        "eds": "wire_eds_60um", "chem_channel": ("wire_60um", "eds_Nb_60um_1000px"),
        "segment": ("wire_60um", "eds_Nb_60um_1000px"), "segment_dark": False, "segment_percentile": 70,
        "segment_kind": "Nb-rich filament",
    },
    "wire_700um": {
        "sample": "Wire", "survey": ("wire_700um", "se_700um_1000px"),
        "eds": "wire_eds_700um", "chem_channel": ("wire_700um", "eds_Nb_700um_1000px"),
        "segment": ("wire_700um", "eds_Cu_700um_1000px"), "segment_dark": False, "segment_percentile": 70,
        "segment_kind": "Cu-rich region in the overview",
    },
}


def assign_ranks(rows: list[dict]) -> list[dict]:
    """Rank every feature inside its scene. Rank 1 is the first feature to inspect."""
    grouped: dict[str, list[dict]] = {}
    for row in rows:
        grouped.setdefault(row["scene"], []).append(row)
    for scene_rows in grouped.values():
        scene_rows.sort(key=feature_rank_key)
        for rank, row in enumerate(scene_rows, start=1):
            row["rank"] = rank
    order = {name: i for i, name in enumerate(SCENES)}
    rows.sort(key=lambda row: (order.get(row["scene"], 99), row["rank"]))
    return rows


def _registrations(catalog) -> dict:
    out = {}
    for spec in register.PAIRS:
        if spec.pair_id in {c["afm_pair"] for c in SCENES.values() if c.get("afm_pair")}:
            out[spec.pair_id] = register.run_pair(spec, catalog)
    return out


def run_all(catalog=None, out_dir=None, query: str = "Find Cu-rich regions with notable surface relief and recommend where to measure roughness") -> dict:
    catalog = catalog if catalog is not None else ingest.load_catalog()
    eds = eds_classifier.run_all(catalog)
    regs = _registrations(catalog)
    features, tiles = [], []
    polymer_si_r = float(eds.get("polymer_si_domain_r", -0.08))
    for scene in SCENES:
        plan = plan_scene(scene, catalog, eds, regs, polymer_si_r=polymer_si_r)
        features += plan["features"]
        tiles += plan["tiles"]
    assign_ranks(features)
    found = apply_query(features, query)
    if out_dir is not None:
        from pathlib import Path

        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(features)[FEATURE_COLUMNS].to_csv(out_dir / "features.csv", index=False)
        pd.DataFrame(tiles).to_csv(out_dir / "next_rois.csv", index=False)
        query_frame = pd.DataFrame(found)
        if len(query_frame):
            query_frame = query_frame[FEATURE_COLUMNS]
        query_frame.to_csv(out_dir / "query_cu_rich_relief.csv", index=False)
    return {"features": features, "tiles": tiles, "query": query, "query_hits": found, "eds": eds}


if __name__ == "__main__":
    pd.set_option("display.width", 220)
    pd.set_option("display.max_colwidth", 60)
    out = run_all(out_dir=ingest.REPO / "outputs" / "planner")
    f = pd.DataFrame(out["features"])
    print(f.groupby(["scene", "kind"]).size())
    cols = ["scene", "rank", "kind", "material", "area_um2", "relief_nm", "primary_contrast_mechanism", "channels", "confidence"]
    print(f[cols].head(25).to_string(index=False))
    t = pd.DataFrame(out["tiles"])
    print(t[t["rank"] <= 3][["scene", "rank", "x_um", "y_um", "score", "reason"]].to_string(index=False))
    print("query hits", len(out["query_hits"]))
