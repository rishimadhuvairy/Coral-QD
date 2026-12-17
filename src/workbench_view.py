"""One-sample picture panel for the marimo workbench.

The four pictures are the SEM frame, the AFM height, the annular BSD height,
and one EDS map. They use the same catalog names as the pipeline. Wire has no
four-quadrant BSD, so that panel does not draw a height image. When the Quantum
Design archives are not under data/raw, the picture is left blank and the slot
names the channel src/ingest.py would load. Numbers come from the CSV tables.
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from src import ingest

TABLES = {
    "qc": "qc/qc_channels.csv",
    "reg": "registration/registration_pairs.csv",
    "closure": "registration/closure_check.csv",
    "height": "surface/height_validation_summary.csv",
    "verdict": "surface/bsd_reconstruction_verdict.csv",
    "surface": "surface/surface_metrology.csv",
    "features": "planner/features.csv",
    "tiles": "planner/next_rois.csv",
    "summary": "stats/metrology_summary.csv",
    "gage": "stats/gage_summary.csv",
    "repeatability": "stats/repeatability.csv",
}

SCENE_ORDER = {"brass_main": 0, "polymer_fine": 1, "wire_60um": 2, "wire_700um": 3}

WIRE_HEIGHT_ABSENT = (
    "Wire has no four-quadrant BSD in this dataset. No reconstructed height image is shown. "
    "Heights on brass and polymer stay comparative, not a certified height standard."
)


def archives_present() -> bool:
    root = ingest.data_root()
    return root.is_dir() and any(root.iterdir())


def load_tables(root: Path) -> dict:
    missing = [name for name in TABLES.values() if not (root / "outputs" / name).exists()]
    tables = {"missing": missing}
    if missing:
        return tables
    for key, name in TABLES.items():
        tables[key] = pd.read_csv(root / "outputs" / name)
    return tables


def _pair(reg: pd.DataFrame, pair_id: str) -> pd.Series:
    return reg.set_index("pair_id").loc[pair_id]


def _shift_sentence(row: pd.Series, what: str) -> str:
    return (
        f"{what}: stage correction {row['stage_offset_dx_um']:+.2f} um in X and "
        f"{row['stage_offset_dy_um']:+.2f} um in Y. Combined uncertainty {row['sigma_total_nm']:.0f} nm. "
        f"Normalized cross-correlation goes from {row['ncc_at_prior']:.2f} to {row['ncc_registered']:.2f}."
    )


def _height_sentence(sample: str, height: pd.DataFrame, verdict: pd.DataFrame) -> str:
    ann = height[(height["sample"] == sample) & height["method"].str.startswith("BSD annular")].iloc[0]
    vendor = height[
        (height["sample"] == sample) & (height["method"] == "Vendor BSD shape-from-shading (2-parameter)")
    ].iloc[0]
    call = verdict[verdict["sample"] == sample].iloc[0]
    return (
        f"Comparative BSD annular height against AFM, four spatial blocks, plane removed: "
        f"mean hold-out RMSE {ann['rmse_nm_mean']:.1f} nm, mean r {ann['pearson_r_mean']:.2f}, "
        f"median uncertainty {call['median_sigma_z_nm']:.0f} nm. "
        f"Vendor gain-calibrated shape-from-shading on the same blocks: "
        f"{vendor['rmse_nm_mean']:.1f} nm RMSE and r {vendor['pearson_r_mean']:.2f}. "
        f"Verdict: {call['verdict']}. Heights are comparative, not a certified height standard."
    )


def beside_text(sample: str, tables: dict) -> str:
    """Registration shift, height error, and uncertainty for the selected sample."""
    reg = tables["reg"]
    if sample == "Brass":
        row = _pair(reg, "brass_afm_trace_to_sem")
        return (
            _shift_sentence(row, "Registration of AFM trace onto the SEM/BSD frame (brass_afm_trace_to_sem)")
            + " "
            + _height_sentence(sample, tables["height"], tables["verdict"])
        )
    if sample == "Polymer":
        row = _pair(reg, "polymer_afm_to_sem")
        stray = _pair(reg, "polymer_se15kv_to_se7p5kv")
        return (
            _shift_sentence(row, "Registration of the 22 um AFM onto the 40 um SEM/BSD frame (polymer_afm_to_sem)")
            + " "
            + (
                f"The 15 kV polymer SE frame against the 7.5 kV SE frame (polymer_se15kv_to_se7p5kv) "
                f"has NCC {stray['ncc_registered']:.2f}, below 0.20, so it stays unregistered "
                f"({stray['status']}). No shift is forced. "
            )
            + _height_sentence(sample, tables["height"], tables["verdict"])
        )
    row = _pair(reg, "wire_afm20_to_se60")
    loop = tables["closure"][tables["closure"]["loop"].str.startswith("wire")].iloc[0]
    return (
        _shift_sentence(row, "Registration of the nested 20 um AFM onto the 60 um SE frame (wire_afm20_to_se60)")
        + " "
        + (
            f"The 20 um AFM, 60 um Nb EDS, and 60 um SE loop closes within {loop['closure_nm']:.0f} nm, "
            f"smaller than its combined uncertainty of {loop['combined_sigma_nm']:.0f} nm. "
        )
        + (
            "Wire has no four-quadrant BSD in this dataset, so there is no BSD height error and no "
            "reconstructed height image. The AFM height is comparative, not a certified height standard."
        )
    )


def scored_text(tables: dict) -> str:
    """Numbers that stay on the page for every sample."""
    gage = tables["gage"].iloc[0]
    qc = tables["qc"]
    counts = qc["status"].value_counts().to_dict()
    rep = tables["repeatability"]
    brass = rep[(rep["sample"] == "Brass") & (rep["comparison"] == "trace vs retrace")].iloc[0]
    summary = tables["summary"]

    def metric(prefix: str) -> float:
        row = summary[summary["metric"].str.startswith(prefix)].iloc[0]
        return float(row["Brass"])

    return (
        f"Across {len(qc)} channels, {int(counts.get('PASS', 0))} pass, {int(counts.get('WARN', 0))} warn, "
        f"{int(counts.get('QUARANTINE', 0))} are quarantined, and {int(counts.get('FAIL', 0))} fail. "
        f"Brass crossed Gage R&R on block Sq is %GRR {float(gage['pct_grr']):.1f} and NDC {float(gage['ndc']):.2f}. "
        f"Brass AFM trace versus retrace RMSE is {brass['rmse_nm']:.2f} nm "
        f"(median absolute difference {brass['median_abs_nm']:.2f} nm). "
        f"The factorial mean hold-out RMSE is {metric('Factorial mean'):.1f} nm and Cpk is {metric('Cpk vs'):.3f} "
        f"against the 50 nm comparison limit. That 50 nm limit is a reporting choice, not a certified tolerance."
    )


def qc_line(sample: str, qc: pd.DataFrame) -> str:
    counts = qc[qc["sample"] == sample]["status"].value_counts().to_dict()
    return (
        f"{sample}: {int(counts.get('PASS', 0))} pass, {int(counts.get('WARN', 0))} warn, "
        f"{int(counts.get('QUARANTINE', 0))} quarantined, {int(counts.get('FAIL', 0))} fail."
    )


def failure_table(sample: str, qc: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in ("channel_id", "sample", "status", "nan_pct", "reasons") if c in qc.columns]
    view = qc[(qc["sample"] == sample) & (qc["status"] == "FAIL")][cols].copy()
    if "nan_pct" in view.columns:
        view["nan_pct"] = view["nan_pct"].round(1)
    return view.reset_index(drop=True)


def unregistered_table(reg: pd.DataFrame) -> pd.DataFrame:
    row = reg[reg["pair_id"] == "polymer_se15kv_to_se7p5kv"].copy()
    cols = [
        c
        for c in (
            "pair_id",
            "status",
            "ncc_at_prior",
            "ncc_registered",
            "sigma_total_nm",
            "note",
        )
        if c in row.columns
    ]
    shown = row[cols].copy()
    for col in ("ncc_at_prior", "ncc_registered"):
        if col in shown.columns:
            shown[col] = shown[col].round(3)
    if "sigma_total_nm" in shown.columns:
        shown["sigma_total_nm"] = shown["sigma_total_nm"].round(0)
    return shown.reset_index(drop=True)


def tile_table(sample: str, tiles: pd.DataFrame) -> pd.DataFrame:
    view = tiles[(tiles["sample"] == sample) & (tiles["rank"] <= 3)].copy()
    view["_ord"] = view["scene"].map(SCENE_ORDER)
    view = view.sort_values(["_ord", "rank"])
    cols = [c for c in ("scene", "rank", "tile_um", "x_um", "y_um", "score", "afm_coverage", "reason") if c in view.columns]
    shown = view[cols].copy()
    for col in ("x_um", "y_um", "afm_coverage"):
        if col in shown.columns:
            shown[col] = shown[col].round(2)
    if "score" in shown.columns:
        shown["score"] = shown["score"].round(4)
    return shown.reset_index(drop=True)


def feature_table(sample: str, features: pd.DataFrame) -> pd.DataFrame:
    view = features[features["sample"] == sample].copy()
    view["_ord"] = view["scene"].map(SCENE_ORDER)
    view = view.sort_values(["_ord", "rank"])
    cols = [
        c
        for c in (
            "rank",
            "scene",
            "kind",
            "material",
            "area_um2",
            "relief_nm",
            "primary_contrast_mechanism",
            "channels",
            "confidence",
        )
        if c in view.columns
    ]
    return view[cols].reset_index(drop=True)


def surface_table(sample: str, surface: pd.DataFrame) -> pd.DataFrame:
    view = surface[(surface["sample"] == sample) & surface["source"].str.startswith("AFM")].copy()
    cols = [c for c in ("source", "field_um", "bow_nm", "warp_pv_nm", "Sa_nm", "Sq_nm", "Sz_nm") if c in view.columns]
    shown = view[cols].copy()
    for col in shown.select_dtypes("number").columns:
        shown[col] = shown[col].round(1)
    return shown.reset_index(drop=True)


def _picture_specs(sample: str) -> list[dict]:
    if sample == "Brass":
        return [
            {
                "role": "sem",
                "scene": "brass_main",
                "name": "sem_secondary_electron",
                "title": "SEM frame",
                "cmap": "gray",
                "caption": "SEM secondary electron (brass_main/sem_secondary_electron).",
            },
            {
                "role": "afm",
                "scene": "brass_main",
                "name": "afm_height_trace_processed",
                "title": "AFM height",
                "cmap": "viridis",
                "caption": (
                    "AFM trace height (brass_main/afm_height_trace_processed). "
                    "Comparative, not a certified height standard."
                ),
            },
            {
                "role": "reconstructed",
                "scene": "brass_main",
                "name": None,
                "title": "Reconstructed height",
                "cmap": "viridis",
                "caption": (
                    "Annular BSD height integral from src/photometric_stereo.py. "
                    "Comparative, not a certified height standard. This is not the vendor shape-from-shading image."
                ),
            },
            {
                "role": "eds",
                "scene": "brass_main",
                "name": "eds_Cu_element_map",
                "title": "EDS map",
                "cmap": "gray",
                "caption": (
                    "EDS Cu map (brass_main/eds_Cu_element_map). "
                    "Relative recorded signal, not a calibrated concentration."
                ),
            },
        ]
    if sample == "Polymer":
        return [
            {
                "role": "sem",
                "scene": "polymer_fine",
                "name": "sem_se_7p5kV",
                "title": "SEM frame",
                "cmap": "gray",
                "caption": (
                    "SEM secondary electron at 7.5 kV (polymer_fine/sem_se_7p5kV). "
                    "The 15 kV frame is not this picture. It stays in the unregistered table."
                ),
            },
            {
                "role": "afm",
                "scene": "polymer_fine",
                "name": "afm_topography_trace_processed",
                "title": "AFM height",
                "cmap": "viridis",
                "caption": (
                    "AFM trace height (polymer_fine/afm_topography_trace_processed). "
                    "Comparative, not a certified height standard."
                ),
            },
            {
                "role": "reconstructed",
                "scene": "polymer_fine",
                "name": None,
                "title": "Reconstructed height",
                "cmap": "viridis",
                "caption": (
                    "Annular BSD height integral from src/photometric_stereo.py. "
                    "Comparative, not a certified height standard. This is not the vendor shape-from-shading image."
                ),
            },
            {
                "role": "eds",
                "scene": "polymer_fine",
                "name": "element_map_Z14_Si",
                "title": "EDS map",
                "cmap": "gray",
                "caption": (
                    "Stored Si element map (polymer_fine/element_map_Z14_Si). "
                    "Relative recorded signal, not a calibrated concentration. "
                    "Classification uses the C and Si lines in the spectral cube. "
                    "No polymer spectrum and no second EDS voltage are added."
                ),
            },
        ]
    return [
        {
            "role": "sem",
            "scene": "wire_60um",
            "name": "se_60um_4000px",
            "title": "SEM frame",
            "cmap": "gray",
            "caption": (
                "SEM secondary electron, 60 um field (wire_60um/se_60um_4000px). "
                "The 700 um overview is listed in the ranked tiles."
            ),
        },
        {
            "role": "afm",
            "scene": "wire_60um",
            "name": "afm_topography_retrace_20um_500px",
            "title": "AFM height",
            "cmap": "viridis",
            "caption": (
                "Nested 20 um AFM height (wire_60um/afm_topography_retrace_20um_500px). "
                "Comparative, not a certified height standard. "
                "The file labelled 60 um is the same scan and is not shown again."
            ),
        },
        {
            "role": "reconstructed",
            "scene": None,
            "name": None,
            "title": "Reconstructed height",
            "cmap": "viridis",
            "caption": "No four-quadrant BSD on wire.",
            "refused": True,
        },
        {
            "role": "eds",
            "scene": "wire_60um",
            "name": "eds_Nb_60um_1000px",
            "title": "EDS map",
            "cmap": "gray",
            "caption": (
                "EDS Nb map (wire_60um/eds_Nb_60um_1000px). "
                "Relative recorded signal, not a calibrated concentration."
            ),
        },
    ]


def _missing_channel(channel_id: str) -> str:
    return (
        f"The microscopy archive is not in this checkout. Channel {channel_id} is what src/ingest.py loads from "
        f"data/raw after python scripts/download_data.py. This picture is blank here. "
        f"The numbers beside it come from the CSV tables."
    )


def _missing_height() -> str:
    return (
        "The annular BSD height is computed from the four quadrant TIFFs by src/photometric_stereo.py when data/raw "
        "is present. It is not stored as a TIFF in git. This picture is blank here. "
        "Heights are comparative, not a certified height standard."
    )


def array_to_png(arr: np.ndarray, cmap: str = "gray") -> bytes:
    """Small PNG for one array. NaN pixels are left blank. No theme is applied."""
    import io

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    image = np.asarray(arr, dtype=np.float32)
    if image.ndim == 3:
        image = image[0]
    step = int(np.ceil(max(image.shape) / 480))
    if step > 1:
        image = image[::step, ::step]
    finite = np.isfinite(image)
    show = np.array(image, copy=True)
    if finite.any():
        lo, hi = np.percentile(image[finite], [1, 99])
        if not np.isfinite(hi) or hi <= lo:
            hi = lo + 1.0
        show = np.clip(show, lo, hi)
    show = np.ma.array(show, mask=~np.isfinite(show))
    fig, ax = plt.subplots(figsize=(3.1, 3.1))
    ax.imshow(show, cmap=cmap, interpolation="nearest")
    ax.set_axis_off()
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=80, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    return buf.getvalue()


@lru_cache(maxsize=1)
def _catalog():
    return tuple(ingest.load_catalog())


@lru_cache(maxsize=2)
def _reconstructed(sample: str) -> np.ndarray:
    from src import photometric_stereo as ps

    data = ps.load_sample(sample, list(_catalog()))
    return ps.evaluate(data)["height_um"]


def _render_slot(spec: dict) -> tuple[bytes | None, str | None]:
    if spec.get("refused"):
        return None, WIRE_HEIGHT_ABSENT
    if spec["role"] == "reconstructed":
        if not archives_present():
            return None, _missing_height()
        try:
            sample = "Brass" if spec["scene"] == "brass_main" else "Polymer"
            return array_to_png(_reconstructed(sample), spec["cmap"]), None
        except Exception:
            return None, _missing_height()
    channel_id = f"{spec['scene']}/{spec['name']}"
    if not archives_present():
        return None, _missing_channel(channel_id)
    try:
        channel = ingest.find(list(_catalog()), spec["scene"], spec["name"])
        return array_to_png(channel.load(), spec["cmap"]), None
    except Exception:
        return None, _missing_channel(channel_id)


def sample_view(sample: str, tables: dict, render: bool = True) -> dict:
    """Pictures, the text beside them, and the short tables under them."""
    pictures = []
    for spec in _picture_specs(sample):
        png, absent = (None, None)
        if render:
            png, absent = _render_slot(spec)
        elif spec.get("refused"):
            absent = WIRE_HEIGHT_ABSENT
        elif spec["role"] == "reconstructed":
            absent = _missing_height() if not archives_present() else None
        elif not archives_present():
            absent = _missing_channel(f"{spec['scene']}/{spec['name']}")
        pictures.append({
            "role": spec["role"],
            "title": spec["title"],
            "caption": spec["caption"],
            "channel_id": None if spec.get("name") is None else f"{spec['scene']}/{spec['name']}",
            "png": png,
            "absent": absent,
            "refused": bool(spec.get("refused")),
        })
    failures = failure_table(sample, tables["qc"])
    return {
        "sample": sample,
        "pictures": pictures,
        "beside": beside_text(sample, tables),
        "scored": scored_text(tables),
        "qc_line": qc_line(sample, tables["qc"]),
        "failures": failures,
        "failure_note": f"{sample} has no FAIL channels.",
        "unregistered": unregistered_table(tables["reg"]),
        "unregistered_note": (
            "polymer_se15kv_to_se7p5kv compares the 15 kV SE frame with the 7.5 kV SE frame. "
            "NCC below 0.20 stays not_registrable. No shift is applied."
        ),
        "tiles": tile_table(sample, tables["tiles"]),
        "features": feature_table(sample, tables["features"]),
        "surface": surface_table(sample, tables["surface"]),
    }
