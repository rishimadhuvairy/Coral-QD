"""One-sample picture panel for the marimo workbench.

The four pictures are the SEM frame, the AFM height, the annular BSD height,
and one EDS map. Those frames are stored in data/workbench and are what the
slots load. Wire has no four-quadrant BSD, so that panel does not draw a height
image. Numbers beside the pictures come from the CSV tables.
"""

from __future__ import annotations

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
    "Wire has no four-quadrant BSD in this dataset. The SEM, AFM, and EDS frames are the pictures for this sample. "
    "Heights on brass and polymer are comparative measurements."
)

FRAME_DIR = ingest.REPO / "data" / "workbench"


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


def _raw_vendor_sentence(sample: str, height: pd.DataFrame) -> str:
    raw = height[
        (height["sample"] == sample) & (height["method"] == "Vendor BSD shape-from-shading (raw um)")
    ]
    if raw.empty:
        return ""
    row = raw.iloc[0]
    return (
        f"The stored-scale vendor map on the same blocks is {row['rmse_nm_mean']:.1f} nm RMSE "
        f"and r {row['pearson_r_mean']:.2f}. "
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
        + _raw_vendor_sentence(sample, height)
        + f"Verdict: {call['verdict']}. Heights are comparative measurements."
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
            "Wire has no four-quadrant BSD in this dataset. The SEM, AFM, and EDS frames are the pictures for this sample. "
            "The AFM height is a comparative measurement."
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
        f"against the 50 nm comparison limit. That 50 nm limit is a reporting choice for this project."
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
            "channels",
            "kind",
            "material",
            "relief_nm",
            "confidence",
            "scene",
            "area_um2",
            "primary_contrast_mechanism",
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
                "file": "brass_sem.tif",
                "caption": "SEM secondary electron, data/workbench/brass_sem.tif (brass_main/sem_secondary_electron).",
            },
            {
                "role": "afm",
                "scene": "brass_main",
                "name": "afm_height_trace_processed",
                "title": "AFM height",
                "cmap": "viridis",
                "file": "brass_afm.tif",
                "caption": (
                    "AFM trace height, data/workbench/brass_afm.tif (brass_main/afm_height_trace_processed). "
                    "Comparative height measurement."
                ),
            },
            {
                "role": "reconstructed",
                "scene": "brass_main",
                "name": None,
                "title": "Reconstructed height",
                "cmap": "viridis",
                "file": "brass_height_um.npy",
                "caption": (
                    "Annular BSD height integral in micrometres, data/workbench/brass_height_um.npy, "
                    "from src/photometric_stereo.py. Comparative height measurement. "
                    "The picture is the annular BSD integral."
                ),
            },
            {
                "role": "eds",
                "scene": "brass_main",
                "name": "eds_Cu_element_map",
                "file": "brass_eds_cu.tif",
                "title": "EDS map",
                "cmap": "gray",
                "caption": (
                    "EDS Cu map, data/workbench/brass_eds_cu.tif (brass_main/eds_Cu_element_map). "
                    "Relative recorded EDS signal."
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
                "file": "polymer_sem_7p5kv.tif",
                "caption": (
                    "SEM secondary electron at 7.5 kV, data/workbench/polymer_sem_7p5kv.tif "
                    "(polymer_fine/sem_se_7p5kV). This panel shows the 7.5 kV scan. "
                    "The 15 kV scan stays separate and unaligned in the unregistered table."
                ),
            },
            {
                "role": "afm",
                "scene": "polymer_fine",
                "name": "afm_topography_trace_processed",
                "title": "AFM height",
                "cmap": "viridis",
                "file": "polymer_afm.tif",
                "caption": (
                    "AFM trace height, data/workbench/polymer_afm.tif "
                    "(polymer_fine/afm_topography_trace_processed). "
                    "Comparative height measurement."
                ),
            },
            {
                "role": "reconstructed",
                "scene": "polymer_fine",
                "name": None,
                "title": "Reconstructed height",
                "cmap": "viridis",
                "file": "polymer_height_um.npy",
                "caption": (
                    "Annular BSD height integral in micrometres, data/workbench/polymer_height_um.npy, "
                    "from src/photometric_stereo.py. Comparative height measurement. "
                    "The picture is the annular BSD integral."
                ),
            },
            {
                "role": "eds",
                "scene": "polymer_fine",
                "name": "element_map_Z14_Si",
                "file": "polymer_eds_si.tif",
                "title": "EDS map",
                "cmap": "gray",
                "caption": (
                    "Stored Si element map, data/workbench/polymer_eds_si.tif "
                    "(polymer_fine/element_map_Z14_Si). "
                    "Relative recorded EDS signal. "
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
            "file": "wire_sem_60um.tif",
            "caption": (
                "SEM secondary electron, 60 um field, data/workbench/wire_sem_60um.tif "
                "(wire_60um/se_60um_4000px). The 700 um overview is listed in the ranked tiles."
            ),
        },
        {
            "role": "afm",
            "scene": "wire_60um",
            "name": "afm_topography_retrace_20um_500px",
            "title": "AFM height",
            "cmap": "viridis",
            "file": "wire_afm_20um.tif",
            "caption": (
                "Nested 20 um AFM height, data/workbench/wire_afm_20um.tif "
                "(wire_60um/afm_topography_retrace_20um_500px). "
                "Comparative height measurement. "
                "The file labelled 60 um holds the same scan, so this panel covers both."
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
            "file": "wire_eds_nb.tif",
            "caption": (
                "EDS Nb map, data/workbench/wire_eds_nb.tif (wire_60um/eds_Nb_60um_1000px). "
                "Relative recorded EDS signal."
            ),
        },
    ]


def frame_path(spec: dict) -> Path | None:
    name = spec.get("file")
    if not name:
        return None
    return FRAME_DIR / name


def load_frame(path: Path) -> np.ndarray:
    """Load a committed TIFF or height array without resampling the stored values."""
    if path.suffix == ".npy":
        return np.load(path)
    import tifffile

    return tifffile.imread(path)


def _missing_frame(spec: dict) -> str:
    name = spec.get("file") or spec.get("title")
    return (
        f"The committed frame {name} is missing from data/workbench. "
        f"The numbers beside this slot still come from the CSV tables."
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


def _render_slot(spec: dict) -> tuple[bytes | None, str | None]:
    if spec.get("refused"):
        return None, WIRE_HEIGHT_ABSENT
    path = frame_path(spec)
    if path is None or not path.is_file():
        return None, _missing_frame(spec)
    try:
        return array_to_png(load_frame(path), spec["cmap"]), None
    except Exception:
        return None, _missing_frame(spec)


def sample_view(sample: str, tables: dict, render: bool = True) -> dict:
    """Pictures, the text beside them, and the short tables under them."""
    pictures = []
    for spec in _picture_specs(sample):
        if spec.get("refused"):
            png, absent = (None, WIRE_HEIGHT_ABSENT)
        elif render:
            png, absent = _render_slot(spec)
        else:
            path = frame_path(spec)
            png, absent = (None, None if path is not None and path.is_file() else _missing_frame(spec))
        channel_id = None if spec.get("name") is None else f"{spec['scene']}/{spec['name']}"
        pictures.append({
            "role": spec["role"],
            "title": spec["title"],
            "caption": spec["caption"],
            "channel_id": channel_id,
            "file": spec.get("file"),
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
