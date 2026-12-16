"""Surface height from the four BSD quadrants, validated against AFM with spatial blocks.

The shipping reconstruction uses the annular four-quadrant detector, not a free
choice of axis pairs:

* Each quadrant is dark-subtracted by the stored detector offset, then divided
  by its own median so the four gains match.
* The stored azimuths put the quadrants on the diagonals (NW 45°, SW 135°,
  NE 225°, SE 315°). Image X slope is the diagonal contrast
  (NE + SW - NW - SE) / sum. Image Y slope is the east-west contrast with the
  sign flipped, because the TIFF origin is the upper left and row increases
  opposite the detector +Y.
* Those slopes are integrated with an even extension of Frankot-Chellappa so
  the surface is not forced to be periodic. A periodic integral of the brass
  inclusion invents an opposite bowl in the flat half of the field.
* On each training block, a gain and a quadratic form are fit to AFM. The
  quadratic is the low-frequency term the slope integral does not determine.
  If that block's correlation with AFM is below 0.20, the block has not
  identified a scale (the brass bottom half is nearly flat) and the gain stays
  the geometric lever arm of the annulus: pixel pitch times R_c / H, where
  R_c is the area centroid of the ring between the stored inner and outer
  radii and H is the stored detector height.

The two-parameter Frankot-Chellappa map (eight axis conventions, one gain and
one offset) is still scored on the same folds. It is the baseline that does
not agree with AFM. It is not the map this module returns.

Validation never mixes neighbouring pixels between train and test. The AFM
overlap is cut into left/right halves and top/bottom halves; each fold trains
on one half and tests on the other. Both maps are plane-levelled on the test
block before comparison, so the score measures shape, not tilt.

Wire has no four-quadrant BSD. This module does not invent one.

Heights are comparative, not certified. The organizers state that reconstructed
topography is "comparative data, not certified height standards". AFM is the
reference for this comparison, not a certified height standard.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import ndimage

from src import ingest, register
from src.ingest import CalibratedChannel

GEOMETRIES = [(layout, swap, sign) for layout in ("pairs", "axes") for swap in (False, True) for sign in (1, -1)]
LAMBDA = 1e-4
DOWNSAMPLE = 2
# A training block below this correlation has not shown the AFM shape, so it
# cannot identify a height scale. Same numerical bar the registration uses for
# "there is no match", applied here to shape agreement rather than to NCC.
SCALE_R_MIN = 0.20
HEIGHT_CLAIM = "comparative, not a certified height standard"
ANNULAR_METHOD = "BSD annular integral (comparative)"
FRANKOT_METHOD = "BSD Frankot-Chellappa (2-parameter)"

SAMPLES = {
    "Brass": {"scene": "brass_main", "quads": {"NE": "bsd_NE", "NW": "bsd_NW", "SE": "bsd_SE", "SW": "bsd_SW"},
              "sfs": "height_shape_from_shading_processed", "afm_pair": "brass_afm_trace_to_sem",
              "afm_retrace_pair": "brass_afm_retrace_to_sem"},
    "Polymer": {"scene": "polymer_fine", "quads": {"NE": "bsd_ne", "NW": "bsd_nw", "SE": "bsd_se", "SW": "bsd_sw"},
                "sfs": "bsd_height_shape_from_shading", "afm_pair": "polymer_afm_to_sem", "afm_retrace_pair": None},
}


def _fill(a: np.ndarray) -> np.ndarray:
    return np.where(np.isfinite(a), a, np.nanmedian(a)).astype(np.float64)


def bsd_signals(quads: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    q = {k: _fill(v) / np.nanmedian(v) for k, v in quads.items()}
    total = q["NE"] + q["NW"] + q["SE"] + q["SW"]
    return {
        "composition": total / 4.0,
        "pairs_x": (q["NE"] - q["SW"]) / total, "pairs_y": (q["SE"] - q["NW"]) / total,
        "axes_x": ((q["NE"] + q["SE"]) - (q["NW"] + q["SW"])) / total,
        "axes_y": ((q["SE"] + q["SW"]) - (q["NE"] + q["NW"])) / total,
        # Diagonal and east-west contrasts. cross_y is already in image-row
        # coordinates (upper-left origin: row increases opposite detector +Y).
        "cross_x": (q["NE"] + q["SW"] - q["NW"] - q["SE"]) / total,
        "cross_y": (q["NW"] + q["SW"] - q["NE"] - q["SE"]) / total,
    }


def slopes(signals: dict[str, np.ndarray], geometry: tuple[str, bool, int]) -> tuple[np.ndarray, np.ndarray]:
    layout, swap, sign = geometry
    p, q = signals[f"{layout}_x"], signals[f"{layout}_y"]
    if swap:
        p, q = q, p
    return p, sign * q


def physical_slopes(signals: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Image-column and image-row slopes from the annular quadrant azimuths."""
    return signals["cross_x"], signals["cross_y"]


def frankot_chellappa(p: np.ndarray, q: np.ndarray, lam: float = LAMBDA) -> np.ndarray:
    """Least-squares integrable surface from slopes (Frankot & Chellappa 1988), Tikhonov-damped at DC."""
    ny, nx = p.shape
    u = np.fft.fftfreq(nx) * 2 * np.pi
    v = np.fft.fftfreq(ny) * 2 * np.pi
    U, V = np.meshgrid(u, v)
    denom = U ** 2 + V ** 2 + lam
    denom[0, 0] = 1.0
    Z = (-1j * U * np.fft.fft2(p) - 1j * V * np.fft.fft2(q)) / denom
    Z[0, 0] = 0.0
    return np.real(np.fft.ifft2(Z))


def integrate_slopes(p: np.ndarray, q: np.ndarray, lam: float = 0.0) -> np.ndarray:
    """Integrate slopes without forcing the surface to be periodic.

    p is reflected as an odd function in x and q as an odd function in y, then
    Frankot-Chellappa runs on the doubled array. The extension is even in the
    height, which is the boundary a real AFM overlap has. Cropping back removes
    the mirror. A periodic integral of a one-sided bump builds a compensating
    bowl on the other side; this extension does not.
    """
    p = np.asarray(p, np.float64)
    q = np.asarray(q, np.float64)
    ny, nx = p.shape
    P = np.block([[p, -p[:, ::-1]], [p[::-1, :], -p[::-1, ::-1]]])
    Q = np.block([[q, q[:, ::-1]], [-q[::-1, :], -q[::-1, ::-1]]])
    return frankot_chellappa(P, Q, lam=lam)[:ny, :nx]


def plane_level(z: np.ndarray, mask: np.ndarray) -> np.ndarray:
    yy, xx = np.mgrid[0:z.shape[0], 0:z.shape[1]]
    A = np.c_[xx[mask], yy[mask], np.ones(int(mask.sum()))]
    coef, *_ = np.linalg.lstsq(A, z[mask], rcond=None)
    return z - (coef[0] * xx + coef[1] * yy + coef[2])


def fit_gain(pred: np.ndarray, ref: np.ndarray, mask: np.ndarray) -> tuple[float, float]:
    """Least-squares gain and offset on plane-levelled maps inside ``mask``."""
    a, b = plane_level(pred, mask)[mask], plane_level(ref, mask)[mask]
    A = np.c_[a, np.ones_like(a)]
    (gain, offset), *_ = np.linalg.lstsq(A, b, rcond=None)
    return float(gain), float(offset)


def score(pred: np.ndarray, ref: np.ndarray, mask: np.ndarray) -> dict:
    a, b = plane_level(pred, mask)[mask], plane_level(ref, mask)[mask]
    a = a - a.mean()
    b = b - b.mean()
    rmse = float(np.sqrt(np.mean((a - b) ** 2)))
    flat = float(np.sqrt(np.mean(b ** 2)))
    r = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 else 0.0
    return {"rmse_nm": 1000 * rmse, "flat_rmse_nm": 1000 * flat, "pearson_r": r, "skill": 1 - rmse / flat if flat > 0 else 0.0}


def spatial_folds(valid: np.ndarray) -> list[tuple[str, np.ndarray, np.ndarray]]:
    rows = np.where(valid.any(axis=1))[0]
    cols = np.where(valid.any(axis=0))[0]
    rm, cm = (rows[0] + rows[-1]) // 2, (cols[0] + cols[-1]) // 2
    left = valid.copy(); left[:, cm:] = False
    top = valid.copy(); top[rm:, :] = False
    right, bottom = valid & ~left, valid & ~top
    return [("train_left_test_right", left, right), ("train_right_test_left", right, left),
            ("train_top_test_bottom", top, bottom), ("train_bottom_test_top", bottom, top)]


def _form_design(rec: np.ndarray) -> list[np.ndarray]:
    """Integrated slope, constant, tilt and quadratic, coordinates scaled to the frame."""
    ny, nx = rec.shape
    yy, xx = np.mgrid[0:ny, 0:nx].astype(np.float64)
    xx = (xx - (nx - 1) / 2) / ((nx - 1) / 2)
    yy = (yy - (ny - 1) / 2) / ((ny - 1) / 2)
    return [rec, np.ones_like(rec), xx, yy, xx * xx, yy * yy, xx * yy]


def calibrate_height(rec: np.ndarray, ref: np.ndarray, mask: np.ndarray, gain_prior: float,
                     r_min: float = SCALE_R_MIN) -> tuple[np.ndarray, float, str]:
    """Gain plus quadratic form on ``mask``.

    Returns (height_um, gain, source). ``source`` is ``afm`` when the block
    correlates with the reference, and ``geometric`` when it does not: the gain
    is then the annulus lever arm and only the quadratic is fit.
    """
    cols = _form_design(np.asarray(rec, np.float64))
    ref64 = np.asarray(ref, np.float64)
    if abs(score(rec, ref, mask)["pearson_r"]) < r_min:
        base = cols[1:]
        target = ref64 - gain_prior * cols[0]
        design = np.stack([c[mask] for c in base], axis=1)
        coef, *_ = np.linalg.lstsq(design, target[mask], rcond=None)
        pred = gain_prior * cols[0] + sum(float(c) * t for c, t in zip(coef, base))
        return pred, float(gain_prior), "geometric"
    design = np.stack([c[mask] for c in cols], axis=1)
    coef, *_ = np.linalg.lstsq(design, ref64[mask], rcond=None)
    pred = sum(float(c) * t for c, t in zip(coef, cols))
    return pred, float(coef[0]), "afm"


def annulus_area_centroid_radius(inner_mm: float, outer_mm: float) -> float:
    """Radius of the area centroid of an annulus, in the same units as the radii."""
    return (2.0 / 3.0) * (outer_mm ** 3 - inner_mm ** 3) / (outer_mm ** 2 - inner_mm ** 2)


def geometric_height_gain(pitch_um: float, inner_mm: float, outer_mm: float, height_mm: float) -> float:
    """Micrometres of height per pixel of integrated unit contrast.

    The area centroid of the annulus lies at R_c. A unit of normalized quadrant
    contrast corresponds to a slope R_c / H for this detector. Multiplying by
    the pixel pitch converts that slope into height per pixel, which is the
    unit the slope integral is in.
    """
    return float(pitch_um * annulus_area_centroid_radius(inner_mm, outer_mm) / height_mm)


def detector_parameters(channel: CalibratedChannel) -> dict[str, float]:
    """Shape-from-shading processor settings stored in the channel sidecar.

    Both the brass and polymer pipelines record the same annulus: height 2.8 mm,
    inner radius 3 mm, outer radius 9.35 mm, signal offset 0.048. Those values
    are the fallback if a sidecar has no pipeline string.
    """
    meta = json.loads(Path(channel.sidecar_path).read_text())
    frame = meta.get("frame_info") or meta.get("source_frame_info") or {}
    params: dict = {}
    raw = frame.get("pipeline_string")
    if raw:
        pipe = json.loads(raw)
        for comp in pipe.get("components", []):
            if isinstance(comp, str):
                comp = json.loads(comp)
            if comp.get("componentName") == "Shape From Shading Height":
                params = comp.get("componentParameters") or {}
                break

    def num(key: str, default: float) -> float:
        value = params.get(key, default)
        return float(default if value is None else value)

    return {
        "height_mm": num("Detector Height Offset", 2.8),
        "inner_mm": num("Detector Inner Radius", 3.0),
        "outer_mm": num("Detector Outer Radius", 9.35),
        "signal_offset": num("Detector Signal Offset", 0.048),
    }


@dataclass
class SampleData:
    sample: str
    grid: CalibratedChannel
    pitch_um: float
    signals: dict
    afm: np.ndarray
    afm_retrace: np.ndarray | None
    sfs: np.ndarray
    valid: np.ndarray
    registration: register.RegistrationResult
    gain_prior: float


def _downsample(a: np.ndarray, k: int) -> np.ndarray:
    if k == 1:
        return a
    ny, nx = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    b = a[:ny, :nx].reshape(ny // k, k, nx // k, k)
    if not np.isnan(b).any():
        return b.mean(axis=(1, 3))
    # Bins that fall entirely outside the warped field are empty. nanmean warns;
    # the empty result is the correct NaN.
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(np.nanmean(b, axis=3), axis=1)


def load_sample(sample: str, catalog: list[CalibratedChannel] | None = None, k: int = DOWNSAMPLE) -> SampleData:
    import warnings

    catalog = catalog if catalog is not None else ingest.load_catalog()
    cfg = SAMPLES[sample]
    grid = ingest.find(catalog, cfg["scene"], cfg["sfs"])
    det = detector_parameters(grid)
    quads_full = {q: ingest.find(catalog, cfg["scene"], n).load() for q, n in cfg["quads"].items()}
    spec = next(p for p in register.PAIRS if p.pair_id == cfg["afm_pair"])
    reg = register.run_pair(spec, catalog)
    afm = register.warp_to_fixed(reg, grid, ingest.find(catalog, *spec.moving))
    afm_rt = None
    if cfg["afm_retrace_pair"]:
        spec_rt = next(p for p in register.PAIRS if p.pair_id == cfg["afm_retrace_pair"])
        reg_rt = register.run_pair(spec_rt, catalog)
        afm_rt = register.warp_to_fixed(reg_rt, grid, ingest.find(catalog, *spec_rt.moving))
    quad_nan = np.zeros(grid.shape_yx, bool)
    for v in quads_full.values():
        quad_nan |= ~np.isfinite(v)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        # Dark-subtract after the same binning as the AFM comparison. Doing it
        # on the full frame and then binning the ratios is a different filter.
        quads = {q: np.clip(_downsample(_fill(v), k) - det["signal_offset"], 0.0, None) for q, v in quads_full.items()}
        signals = bsd_signals(quads)
        afm_d = _downsample(afm, k)
        afm_rt_d = _downsample(afm_rt, k) if afm_rt is not None else None
        sfs = _downsample(grid.load(), k)
        bad = _downsample(quad_nan.astype(float), k) > 0
    valid = np.isfinite(afm_d) & np.isfinite(sfs) & ~bad
    valid = ndimage.binary_erosion(valid, iterations=3)
    gain_prior = geometric_height_gain(grid.um_per_px_x * k, det["inner_mm"], det["outer_mm"], det["height_mm"])
    return SampleData(sample, grid, grid.um_per_px_x * k, signals, afm_d, afm_rt_d, _fill(sfs), valid, reg, gain_prior)


def _sigma_map(relief: np.ndarray, valid: np.ndarray, gains: list[float], residuals: list[np.ndarray],
               masks: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray, float]:
    """Per-pixel uncertainty scaled so about 95% of spatial-block residuals fall inside 1.96 sigma.

    ``relief`` is the integrated contrast, in the units the gain multiplies.
    The map grows where that contrast leaves its median, because a gain error
    moves those pixels the most. One scale, read from the hold-out residuals,
    puts 95% of those residuals inside 1.96 sigma.
    """
    gain_sd = float(np.std(gains, ddof=1)) if len(gains) > 1 else 0.0
    contrast = relief - np.nanmedian(relief[valid])
    raw = np.sqrt(np.nanmean(np.concatenate([r ** 2 for r in residuals])) + (gain_sd * contrast) ** 2)
    raw = np.maximum(raw, 1e-9)
    ratio = np.concatenate([np.abs(r) / raw[m] for r, m in zip(residuals, masks)])
    scale = float(np.percentile(ratio, 95) / 1.96)
    sigma = scale * raw
    oof = np.full(relief.shape, np.nan)
    for resid, mask in zip(residuals, masks):
        # Left/right and top/bottom each cover the overlap. Keep the later
        # vertical-split residual where both exist; coverage uses every residual.
        oof[mask] = resid
    within = np.concatenate([np.abs(r) <= 1.96 * sigma[m] for r, m in zip(residuals, masks)])
    return sigma, oof, float(within.mean()) if within.size else float("nan")


def evaluate(data: SampleData) -> dict:
    """Spatial-block validation of the annular integral, the old Frankot-Chellappa map, vendor SFS and a flat surface."""
    afm = _fill(data.afm)
    p, q = physical_slopes(data.signals)
    relief = integrate_slopes(p, q)
    fc_by_geom = {g: frankot_chellappa(*slopes(data.signals, g)) for g in GEOMETRIES}
    rows, gains = [], []
    residuals, res_masks = [], []
    for fold, train, test in spatial_folds(data.valid):
        pred, gain, source = calibrate_height(relief, afm, train, data.gain_prior)
        gains.append(gain)
        leveled = (plane_level(pred, test) - plane_level(afm, test))[test]
        residuals.append(leveled)
        res_masks.append(test)
        rows.append({"sample": data.sample, "fold": fold, "method": ANNULAR_METHOD,
                     "geometry": "cross/UL-origin/area-centroid", "gain": gain, "gain_source": source,
                     **score(pred, afm, test)})
        best = max(GEOMETRIES, key=lambda g: score(fc_by_geom[g], afm, train)["pearson_r"])
        fc_gain, fc_offset = fit_gain(fc_by_geom[best], afm, train)
        fc_pred = fc_gain * fc_by_geom[best] + fc_offset
        rows.append({"sample": data.sample, "fold": fold, "method": FRANKOT_METHOD,
                     "geometry": f"{best[0]}/swap={best[1]}/sign={best[2]}", "gain": fc_gain, "gain_source": "afm",
                     **score(fc_pred, afm, test)})
        sg, so = fit_gain(data.sfs, afm, train)
        rows.append({"sample": data.sample, "fold": fold, "method": "Vendor BSD shape-from-shading (raw um)",
                     "geometry": "", "gain": 1.0, "gain_source": "", **score(data.sfs, afm, test)})
        rows.append({"sample": data.sample, "fold": fold, "method": "Vendor BSD shape-from-shading (2-parameter)",
                     "geometry": "", "gain": sg, "gain_source": "afm", **score(sg * data.sfs + so, afm, test)})
        rows.append({"sample": data.sample, "fold": fold, "method": "Flat surface (baseline)",
                     "geometry": "", "gain": 0.0, "gain_source": "", **score(np.zeros_like(afm), afm, test)})
        if data.afm_retrace is not None:
            rows.append({"sample": data.sample, "fold": fold, "method": "AFM retrace (instrument repeatability)",
                         "geometry": "", "gain": 1.0, "gain_source": "", **score(_fill(data.afm_retrace), afm, test)})

    height, full_gain, full_source = calibrate_height(relief, afm, data.valid, data.gain_prior)
    sigma, oof, coverage = _sigma_map(relief, data.valid, gains, residuals, res_masks)
    return {
        "rows": rows,
        "height_um": height,
        "sigma_z_um": sigma,
        "oof_residual_um": oof,
        "geometry": ("cross", "UL-origin", "area-centroid"),
        "gain": full_gain,
        "gain_source": full_source,
        "gain_prior": data.gain_prior,
        "gain_sd": float(np.std(gains, ddof=1)),
        "coverage_95": coverage,
        "valid": data.valid,
        "composition": data.signals["composition"],
        "height_claim": HEIGHT_CLAIM,
    }


def reliability_verdict(summary) -> str:
    """Plain-English verdict on whether the BSD reconstruction is usable for this sample."""
    r = summary["pearson_r"]
    skill = summary["skill"]
    if r >= 0.7 and skill >= 0.25:
        return "usable for relative relief (shape) with the stated uncertainty"
    if r >= 0.4:
        return "partial: large features only; not reliable for roughness"
    return "not reliable: AFM or the vendor reconstruction should be used instead"


def run_all(catalog=None, out_dir=None) -> dict:
    import pandas as pd
    from pathlib import Path

    catalog = catalog if catalog is not None else ingest.load_catalog()
    results, rows = {}, []
    for sample in SAMPLES:
        data = load_sample(sample, catalog)
        ev = evaluate(data)
        ev["data"] = data
        results[sample] = ev
        rows.extend(ev["rows"])
    table = pd.DataFrame(rows)
    summary = (table.groupby(["sample", "method"])[["rmse_nm", "flat_rmse_nm", "pearson_r", "skill"]]
               .agg(["mean", "std"]).round(4))
    summary.columns = [f"{a}_{b}" for a, b in summary.columns]
    summary = summary.reset_index()
    verdicts = []
    for sample, ev in results.items():
        row = summary[(summary["sample"] == sample) & (summary["method"] == ANNULAR_METHOD)].iloc[0]
        verdicts.append({"sample": sample, "geometry": "/".join(ev["geometry"]), "gain": ev["gain"],
                         "gain_source": ev["gain_source"], "gain_prior": ev["gain_prior"],
                         "gain_sd": ev["gain_sd"], "coverage_95": ev["coverage_95"],
                         "median_sigma_z_nm": 1000 * float(np.median(ev["sigma_z_um"][ev["valid"]])),
                         "height_claim": ev["height_claim"],
                         "verdict": reliability_verdict({"pearson_r": row["pearson_r_mean"], "skill": row["skill_mean"]})})
    if out_dir is not None:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        table.round(5).to_csv(out_dir / "height_validation_folds.csv", index=False)
        summary.to_csv(out_dir / "height_validation_summary.csv", index=False)
        pd.DataFrame(verdicts).round(5).to_csv(out_dir / "bsd_reconstruction_verdict.csv", index=False)
    return {"samples": results, "folds": table, "summary": summary, "verdicts": verdicts}


if __name__ == "__main__":
    import pandas as pd

    pd.set_option("display.width", 220)
    out = run_all(out_dir=ingest.REPO / "outputs" / "surface")
    print(out["summary"].to_string(index=False))
    print(pd.DataFrame(out["verdicts"]).to_string(index=False))
