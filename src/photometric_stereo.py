"""Surface height from the four BSD quadrants, validated against AFM with spatial blocks.

Physics model (Lambertian-like 4-quadrant BSD):

* composition contrast  C = mean of the four quadrants (each normalized by its median)
* surface slopes        p, q = differences of opposite quadrants divided by their sum
* height                z = gain * FrankotChellappa(p, q) + offset

Only two numbers are fitted per sample: ``gain`` and ``offset``. The detector
geometry (which quadrant pair maps to image X and the sign of Y) is a discrete
choice among eight candidates, picked on the training block only.

Validation never mixes neighbouring pixels between train and test. The AFM overlap
is cut into left/right halves and top/bottom halves (four folds); each fold trains
on one half and tests on the other. Both maps are plane-levelled on their own block
before comparison, so the score measures shape, not tilt.

Benchmarks on the same folds: the vendor's saved BSD shape-from-shading height
(raw, in um, and with the same 2-parameter calibration) and a flat surface.

Heights are comparative, not certified: the organizers state that reconstructed
topography is "comparative data, not certified height standards". AFM is the
reference here, not ground truth in a metrology-standard sense.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage

from src import ingest, register
from src.ingest import CalibratedChannel

GEOMETRIES = [(layout, swap, sign) for layout in ("pairs", "axes") for swap in (False, True) for sign in (1, -1)]
LAMBDA = 1e-4
DOWNSAMPLE = 2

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
    }


def slopes(signals: dict[str, np.ndarray], geometry: tuple[str, bool, int]) -> tuple[np.ndarray, np.ndarray]:
    layout, swap, sign = geometry
    p, q = signals[f"{layout}_x"], signals[f"{layout}_y"]
    if swap:
        p, q = q, p
    return p, sign * q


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


def _downsample(a: np.ndarray, k: int) -> np.ndarray:
    if k == 1:
        return a
    ny, nx = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    b = a[:ny, :nx].reshape(ny // k, k, nx // k, k)
    with np.errstate(invalid="ignore"):
        return np.nanmean(np.nanmean(b, axis=3), axis=1) if np.isnan(b).any() else b.mean(axis=(1, 3))


def load_sample(sample: str, catalog: list[CalibratedChannel] | None = None, k: int = DOWNSAMPLE) -> SampleData:
    import warnings

    catalog = catalog if catalog is not None else ingest.load_catalog()
    cfg = SAMPLES[sample]
    grid = ingest.find(catalog, cfg["scene"], cfg["sfs"])
    quads = {q: ingest.find(catalog, cfg["scene"], n).load() for q, n in cfg["quads"].items()}
    spec = next(p for p in register.PAIRS if p.pair_id == cfg["afm_pair"])
    reg = register.run_pair(spec, catalog)
    afm = register.warp_to_fixed(reg, grid, ingest.find(catalog, *spec.moving))
    afm_rt = None
    if cfg["afm_retrace_pair"]:
        spec_rt = next(p for p in register.PAIRS if p.pair_id == cfg["afm_retrace_pair"])
        reg_rt = register.run_pair(spec_rt, catalog)
        afm_rt = register.warp_to_fixed(reg_rt, grid, ingest.find(catalog, *spec_rt.moving))
    quad_nan = np.zeros(grid.shape_yx, bool)
    for v in quads.values():
        quad_nan |= ~np.isfinite(v)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        signals = {key: _downsample(val, k) for key, val in bsd_signals(quads).items()}
        afm_d = _downsample(afm, k)
        afm_rt_d = _downsample(afm_rt, k) if afm_rt is not None else None
        sfs = _downsample(grid.load(), k)
        bad = _downsample(quad_nan.astype(float), k) > 0
    valid = np.isfinite(afm_d) & np.isfinite(sfs) & ~bad
    valid = ndimage.binary_erosion(valid, iterations=3)
    return SampleData(sample, grid, grid.um_per_px_x * k, signals, afm_d, afm_rt_d, _fill(sfs), valid, reg)


def evaluate(data: SampleData) -> dict:
    """4-fold spatial-block validation of BSD-FC, vendor SFS and a flat surface against AFM."""
    afm = _fill(data.afm)
    fc_by_geom = {g: frankot_chellappa(*slopes(data.signals, g)) for g in GEOMETRIES}
    rows, gains, geoms = [], [], []
    oof = np.full(afm.shape, np.nan)
    for fold, train, test in spatial_folds(data.valid):
        best = max(GEOMETRIES, key=lambda g: score(fc_by_geom[g], afm, train)["pearson_r"])
        gain, offset = fit_gain(fc_by_geom[best], afm, train)
        pred = gain * fc_by_geom[best] + offset
        gains.append(gain); geoms.append(best)
        if fold.startswith("train_left") or fold.startswith("train_right"):
            oof[test] = (plane_level(pred, test) - plane_level(afm, test))[test]
        rows.append({"sample": data.sample, "fold": fold, "method": "BSD Frankot-Chellappa (2-parameter)",
                     "geometry": f"{best[0]}/swap={best[1]}/sign={best[2]}", "gain": gain, **score(pred, afm, test)})
        sg, so = fit_gain(data.sfs, afm, train)
        rows.append({"sample": data.sample, "fold": fold, "method": "Vendor BSD shape-from-shading (raw um)",
                     "geometry": "", "gain": 1.0, **score(data.sfs, afm, test)})
        rows.append({"sample": data.sample, "fold": fold, "method": "Vendor BSD shape-from-shading (2-parameter)",
                     "geometry": "", "gain": sg, **score(sg * data.sfs + so, afm, test)})
        rows.append({"sample": data.sample, "fold": fold, "method": "Flat surface (baseline)",
                     "geometry": "", "gain": 0.0, **score(np.zeros_like(afm), afm, test)})
        if data.afm_retrace is not None:
            rows.append({"sample": data.sample, "fold": fold, "method": "AFM retrace (instrument repeatability)",
                         "geometry": "", "gain": 1.0, **score(_fill(data.afm_retrace), afm, test)})

    final_geom = max(set(geoms), key=geoms.count)
    full_gain, full_offset = fit_gain(fc_by_geom[final_geom], afm, data.valid)
    height = full_gain * fc_by_geom[final_geom] + full_offset
    gain_sd = float(np.std(gains, ddof=1))
    resid_rms = float(np.sqrt(np.nanmean(oof ** 2)))
    sigma_map = np.sqrt((gain_sd * (fc_by_geom[final_geom] - np.median(fc_by_geom[final_geom]))) ** 2 + resid_rms ** 2)
    within = np.abs(oof[np.isfinite(oof)]) <= 1.96 * sigma_map[np.isfinite(oof)]
    return {
        "rows": rows,
        "height_um": height,
        "sigma_z_um": sigma_map,
        "oof_residual_um": oof,
        "geometry": final_geom,
        "gain": full_gain,
        "gain_sd": gain_sd,
        "coverage_95": float(within.mean()) if within.size else float("nan"),
        "valid": data.valid,
        "composition": data.signals["composition"],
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
        row = summary[(summary["sample"] == sample) & summary["method"].str.startswith("BSD Frankot")].iloc[0]
        verdicts.append({"sample": sample, "geometry": "/".join(map(str, ev["geometry"])), "gain": ev["gain"],
                         "gain_sd": ev["gain_sd"], "coverage_95": ev["coverage_95"],
                         "median_sigma_z_nm": 1000 * float(np.median(ev["sigma_z_um"][ev["valid"]])),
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
