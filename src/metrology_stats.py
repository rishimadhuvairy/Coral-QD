"""Repeatability, Gage R&R, a 2^3 factorial, and the JMP export.

These are the extra metrology layer. They are not part of the challenge scoring.

* Repeatability: AFM trace against retrace, and acquired against processed, in nm.
* Gage R&R: one roughness number (Sq) per spatial block, crossed with the
  measurement method. %GRR and NDC follow the AIAG definitions.
* Factorial: registration x integrator damping x quadrant subset, eight runs,
  response = Brass hold-out RMSE in nm. ANOVA, effects, and Cpk against a
  stated 50 nm comparison limit. That limit is a reporting choice, not a
  certified tolerance.

    python -m src.metrology_stats
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import ndimage
import statsmodels.formula.api as smf

from src import ingest, photometric_stereo as ps
from src import surface_metrology as sm

SPEC_NM = 50.0
BLOCKS = 4


def _level(z: np.ndarray) -> np.ndarray:
    m = np.isfinite(z)
    if m.sum() < 10:
        return z
    _, plane = sm.fit_plane(np.where(m, z, np.nanmean(z)), 1.0, m)
    out = z - plane
    out[~m] = np.nan
    return out


def _sq_nm(z: np.ndarray) -> float:
    v = z[np.isfinite(z)]
    if v.size < 10:
        return float("nan")
    v = v - v.mean()
    return 1000 * float(np.sqrt(np.mean(v ** 2)))


def _blocks(shape, n=BLOCKS):
    ys = np.linspace(0, shape[0], n + 1).astype(int)
    xs = np.linspace(0, shape[1], n + 1).astype(int)
    for i in range(n):
        for j in range(n):
            yield f"r{i}c{j}", slice(ys[i], ys[i + 1]), slice(xs[j], xs[j + 1])


def repeatability(catalog) -> pd.DataFrame:
    """Trace/retrace and acquired/processed disagreement, in nm, plane removed."""
    pairs = [
        ("Brass", "brass_main", "afm_height_trace_processed", "afm_height_retrace_processed", "trace vs retrace"),
        ("Brass", "brass_main", "afm_height_trace_acquired", "afm_height_trace_processed", "acquired vs processed"),
        ("Polymer", "polymer_fine", "afm_topography_trace_processed", "afm_topography_retrace_processed", "trace vs retrace"),
        ("Polymer", "polymer_fine", "fire_topography_trace_processed", "fire_topography_retrace_processed", "FIRE topography trace vs retrace"),
        ("Polymer", "polymer_broad", "afm_topography_trace", "afm_topography_retrace", "trace vs retrace, broad area"),
    ]
    rows = []
    for sample, scene, a, b, kind in pairs:
        A = _level(ingest.find(catalog, scene, a).load())
        B = _level(ingest.find(catalog, scene, b).load())
        d = (A - B)[np.isfinite(A) & np.isfinite(B)]
        rows.append({"sample": sample, "comparison": kind, "n_pixels": int(d.size),
                     "rmse_nm": round(1000 * float(np.sqrt(np.mean(d ** 2))), 2),
                     "median_abs_nm": round(1000 * float(np.median(np.abs(d))), 2),
                     "p95_abs_nm": round(1000 * float(np.percentile(np.abs(d), 95)), 2)})
    return pd.DataFrame(rows)


def _brass_maps(catalog) -> dict[str, np.ndarray]:
    """Height maps on the AFM grid: trace, retrace, vendor SFS, our BSD reconstruction."""
    data = ps.load_sample("Brass", catalog, k=2)
    ev = ps.evaluate(data)
    afm = data.afm
    sfs = data.sfs
    ours = ev["height_um"]
    rt = data.afm_retrace
    valid = data.valid
    maps = {"AFM trace": afm, "AFM retrace": rt, "Vendor SFS": sfs, "Coral-QD BSD": ours}
    return {k: np.where(valid, v, np.nan) for k, v in maps.items()}


def gage_rr(catalog) -> dict:
    maps = _brass_maps(catalog)
    rows = []
    for name, img in maps.items():
        levelled = _level(img)
        for part, ys, xs in _blocks(img.shape):
            rows.append({"part": part, "method": name, "Sq_nm": _sq_nm(levelled[ys, xs])})
    df = pd.DataFrame(rows).dropna()
    model = smf.ols("Sq_nm ~ C(part) + C(method)", df).fit()
    table = sm_anova(model)
    ms_part = _ms(table, "C(part)")
    ms_method = _ms(table, "C(method)")
    ms_e = _ms(table, "Residual")
    n_method = df["method"].nunique()
    n_part = df["part"].nunique()
    var_repeat = ms_e
    var_method = max(0.0, (ms_method - ms_e) / n_part)
    var_part = max(0.0, (ms_part - ms_e) / n_method)
    grr = np.sqrt(var_repeat + var_method)
    pv = np.sqrt(var_part)
    tv = np.sqrt(grr ** 2 + pv ** 2)
    summary = {
        "parts": n_part, "methods": n_method, "response": "block Sq (nm), plane removed",
        "repeatability_sd_nm": round(np.sqrt(var_repeat), 2),
        "method_sd_nm": round(np.sqrt(var_method), 2),
        "part_sd_nm": round(pv, 2),
        "grr_nm": round(grr, 2), "pct_grr": round(100 * grr / tv, 1),
        "ndc": round(1.41 * pv / grr, 2) if grr else float("inf"),
        "note": "Crossed part x method on Brass. Repeatability here is the residual, "
                "which includes trace/retrace and block noise. Not a certified MSA study.",
    }
    return {"measurements": df, "anova": table, "summary": summary, "model": model}


def sm_anova(model) -> pd.DataFrame:
    import statsmodels.api as sm

    return sm.stats.anova_lm(model, typ=2)


def _ms(table, term) -> float:
    return float(table.loc[term, "sum_sq"] / table.loc[term, "df"])


def factorial(catalog) -> dict:
    """2^3 on Brass: registration, damping, and which quadrants, response = hold-out RMSE."""
    data = ps.load_sample("Brass", catalog, k=4)
    quads = _quads(catalog, 4)
    afm = ps._fill(data.afm)
    runs = []
    for reg in (0, 1):
        ref = afm if reg else _stage_prior_afm(catalog, data)
        for lam in (0.0, 1e-3):
            for subset in ("all four", "NE and SW only"):
                q = dict(quads)
                if subset != "all four":
                    q["NW"], q["SE"] = q["NE"], q["SW"]
                sig = ps.bsd_signals(q)
                pred = ps.frankot_chellappa(*ps.slopes(sig, ("axes", True, -1)), lam=lam if lam else 0.0)
                for fold, train, test in ps.spatial_folds(data.valid):
                    if "top" in fold:
                        continue
                    gain, offset = ps.fit_gain(pred, ref, train)
                    runs.append({"registration": "registered" if reg else "stage prior",
                                 "damping": lam, "quadrants": subset, "fold": fold,
                                 "rmse_nm": ps.score(gain * pred + offset, ref, test)["rmse_nm"]})
    df = pd.DataFrame(runs)
    df["A"] = (df["registration"] == "registered").astype(int)
    df["B"] = (df["damping"] > 0).astype(int)
    df["C"] = (df["quadrants"] == "all four").astype(int)
    model = smf.ols("rmse_nm ~ A + B + C + A:B + A:C + B:C + A:B:C", df).fit()
    effects = []
    for term in ("A", "B", "C", "A:B", "A:C", "B:C", "A:B:C"):
        effects.append({"term": {"A": "registration", "B": "damping", "C": "quadrants"}.get(term, term),
                        "effect_nm": round(2 * float(model.params[term]), 2),
                        "p_value": float(model.pvalues[term])})
    effects = sorted(effects, key=lambda r: -abs(r["effect_nm"]))
    sigma = float(df["rmse_nm"].std(ddof=1))
    mean = float(df["rmse_nm"].mean())
    cpk = (SPEC_NM - mean) / (3 * sigma) if sigma else float("inf")
    return {"runs": df.drop(columns=["A", "B", "C"]), "effects": pd.DataFrame(effects),
            "anova": sm_anova(model), "mean_rmse_nm": round(mean, 2), "sd_nm": round(sigma, 2),
            "spec_nm": SPEC_NM, "cpk": round(cpk, 3),
            "cpk_note": f"Cpk uses an upper comparison limit of {SPEC_NM:.0f} nm chosen for this report. "
                        "It is not a certified tolerance, and a negative Cpk means the mean exceeds it."}


def _stage_prior_afm(catalog, data: ps.SampleData) -> np.ndarray:
    """AFM resampled by stage coordinates alone, on the same grid as ``data``."""
    from src import register

    spec = next(p for p in register.PAIRS if p.pair_id == "brass_afm_trace_to_sem")
    moving = ingest.find(catalog, *spec.moving)
    prior = register.RegistrationResult(
        pair_id="stage", sample="Brass", fixed_id=data.grid.channel_id, moving_id=moving.channel_id,
        representation="height", pitch_um=data.grid.um_per_px_x,
        prior_top_left_px=(0, 0), found_top_left_px=(
            (moving.y_start_um - data.grid.y_start_um) / data.grid.um_per_px_y,
            (moving.x_start_um - data.grid.x_start_um) / data.grid.um_per_px_x),
        stage_offset_um=(0, 0), sigma_nm=(0, 0), ncc_at_prior=0, ncc_registered=0,
        overlap_fraction=0, ecc_cc=None, method_gap_nm=0)
    warped = register.warp_to_fixed(prior, data.grid, moving)
    return ps._fill(ps._downsample(warped, ps.DOWNSAMPLE * 2))


def _quads(catalog, k: int) -> dict:
    cfg = ps.SAMPLES["Brass"]
    out = {}
    for name, fname in cfg["quads"].items():
        out[name] = ps._downsample(ps._fill(ingest.find(catalog, cfg["scene"], fname).load()), k)
    return out


def write_jsl(path) -> None:
    path.write_text("""// Coral-QD: open the metrology tables in JMP.
// Run from this directory: File > Open > open_in_jmp.jsl
// The comparison limit of 50 nm is a reporting choice, not a certified tolerance.

here = Get Default Directory();
grr = Open(here || "outputs/stats/gage_measurements.csv");
grr << Variability Chart(Y(:Sq_nm), X(:part), Grouping(:method), Std Dev Chart(1));
grr << Distribution(Continuous Distribution(Column(:Sq_nm), Process Capability(USL(50))));

doe = Open(here || "outputs/stats/factorial_runs.csv");
Fit Model(
    Y(:rmse_nm),
    Effects(:registration, :damping, :quadrants,
            :registration * :damping, :registration * :quadrants, :damping * :quadrants),
    Personality("Standard Least Squares"),
    Emphasis("Effect Leverage"),
    Run
);
""")


def run_all(catalog=None, out_dir=None) -> dict:
    from pathlib import Path

    catalog = catalog if catalog is not None else ingest.load_catalog()
    rep = repeatability(catalog)
    grr = gage_rr(catalog)
    doe = factorial(catalog)
    summary = pd.DataFrame([
        {"metric": "AFM trace vs retrace RMSE (nm)", "Brass": _get(rep, "Brass", "trace vs retrace"),
         "Polymer": _get(rep, "Polymer", "trace vs retrace")},
        {"metric": "Gage %GRR (Brass block Sq, 4 methods)", "Brass": grr["summary"]["pct_grr"], "Polymer": None},
        {"metric": "Gage NDC", "Brass": grr["summary"]["ndc"], "Polymer": None},
        {"metric": "Factorial mean hold-out RMSE (nm)", "Brass": doe["mean_rmse_nm"], "Polymer": None},
        {"metric": f"Cpk vs {SPEC_NM:.0f} nm comparison limit", "Brass": doe["cpk"], "Polymer": None},
    ])
    if out_dir is not None:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        rep.to_csv(out_dir / "repeatability.csv", index=False)
        grr["measurements"].round(3).to_csv(out_dir / "gage_measurements.csv", index=False)
        grr["anova"].to_csv(out_dir / "gage_anova.csv")
        pd.DataFrame([grr["summary"]]).to_csv(out_dir / "gage_summary.csv", index=False)
        doe["runs"].round(3).to_csv(out_dir / "factorial_runs.csv", index=False)
        doe["effects"].to_csv(out_dir / "factorial_effects.csv", index=False)
        doe["anova"].to_csv(out_dir / "factorial_anova.csv")
        summary.to_csv(out_dir / "metrology_summary.csv", index=False)
        write_jsl(ingest.REPO / "open_in_jmp.jsl")
    return {"repeatability": rep, "gage": grr, "factorial": doe, "summary": summary}


def _get(rep, sample, kind) -> float:
    hit = rep[(rep["sample"] == sample) & (rep["comparison"] == kind)]
    return float(hit["rmse_nm"].iloc[0]) if len(hit) else float("nan")


if __name__ == "__main__":
    pd.set_option("display.width", 200)
    out = run_all(out_dir=ingest.REPO / "outputs" / "stats")
    print(out["repeatability"].to_string(index=False))
    print(out["gage"]["summary"])
    print(out["factorial"]["runs"].to_string(index=False))
    print(out["factorial"]["effects"].to_string(index=False))
    print("Cpk", out["factorial"]["cpk"])
