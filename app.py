import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    from pathlib import Path

    root = Path(__file__).resolve().parent
    return mo, pd, root


@app.cell
def _(mo, pd, root):
    def table(name):
        path = root / "outputs" / name
        if not path.exists():
            return None
        return pd.read_csv(path)

    missing = [n for n in ("qc/qc_channels.csv", "registration/registration_pairs.csv",
                           "surface/height_validation_summary.csv", "planner/features.csv",
                           "stats/metrology_summary.csv") if not (root / "outputs" / n).exists()]
    mo.stop(bool(missing), mo.callout("Tables are missing. From the repo root run: python scripts/run_workbench.py", kind="warn"))
    qc, reg, height, features, summary = (table(n) for n in (
        "qc/qc_channels.csv", "registration/registration_pairs.csv", "surface/height_validation_summary.csv",
        "planner/features.csv", "stats/metrology_summary.csv"))
    return features, height, qc, reg, summary, table


@app.cell
def _(mo, qc):
    sample = mo.ui.dropdown(["All", "Brass", "Polymer", "Wire"], value="All", label="Sample")
    status = mo.ui.dropdown(["All", "PASS", "WARN", "QUARANTINE", "FAIL"], value="All", label="QC status")
    query = mo.ui.text(value="Cu-rich high relief", label="Feature query")
    mo.vstack([mo.md("# Coral-QD"), mo.md("Challenge 1.22. Heights are comparative. Registration is not certified."),
               mo.hstack([sample, status])])
    return query, sample, status


@app.cell
def _(mo, qc, sample, status):
    view = qc
    if sample.value != "All":
        view = view[view["sample"] == sample.value]
    if status.value != "All":
        view = view[view["status"] == status.value]
    qc_cols = [c for c in ("channel_id", "sample", "modality", "status", "um_per_px_x", "um_per_px_y",
                           "aspect_anisotropy_pct", "nan_pct", "reasons") if c in view.columns]
    qc_tab = mo.vstack([
        mo.md("## QC gate"),
        mo.md(f"{len(view)} channels. QUARANTINE means the number is not quantitative."),
        mo.ui.table(view[qc_cols], page_size=12),
    ])
    return (qc_tab,)


@app.cell
def _(mo, reg):
    reg_cols = [c for c in ("pair_id", "status", "stage_offset_dx_um", "stage_offset_dy_um", "sigma_total_nm",
                            "ncc_registered", "ncc_at_prior") if c in reg.columns]
    shown = reg[reg_cols].copy()
    for c in shown.select_dtypes("number").columns:
        shown[c] = shown[c].round(3)
    reg_tab = mo.vstack([
        mo.md("## Registration"),
        mo.md("Offset is the correction to the stage coordinates, in micrometres. Sigma is the uncertainty, in nanometres."),
        mo.ui.table(shown, page_size=12),
    ])
    return (reg_tab,)


@app.cell
def _(height, mo, root, table):
    verdict = table("surface/bsd_reconstruction_verdict.csv")
    surface = table("surface/surface_metrology.csv")
    height_blocks = [mo.md("## Height, bow and roughness"),
                     mo.md("Hold-out RMSE against AFM. The two-parameter BSD model is kept, and the verdict says where it is not reliable."),
                     mo.ui.table(height.round(2), page_size=12)]
    if verdict is not None:
        height_blocks.append(mo.ui.table(verdict.round(2)))
    height_chart = root / "outputs" / "figures" / "height_rmse.png"
    if height_chart.exists():
        height_blocks.append(mo.image(src=str(height_chart)))
    if surface is not None:
        keep = [c for c in ("sample", "source", "bow_nm", "warp_pv_nm", "Sa_nm", "Sq_nm", "Sz_nm") if c in surface.columns]
        height_blocks.append(mo.ui.table(surface[keep].round(1), page_size=12))
    height_tab = mo.vstack(height_blocks)
    return (height_tab,)


@app.cell
def _(features, mo, pd, query, table):
    from src.correlative_planner import apply_query

    hits = apply_query(features.to_dict("records"), query.value)
    tiles = table("planner/next_rois.csv")
    top = tiles[tiles["rank"] <= 3] if tiles is not None else None
    roi_tab = mo.vstack([
        mo.md("## Features and the next 20 um scan"),
        query,
        mo.md(f"{len(hits)} features match."),
        mo.ui.table(pd.DataFrame(hits), page_size=8) if hits else mo.md("_No match._"),
        mo.md("Highest-ranked 20 x 20 um tiles."),
        mo.ui.table(top.round(3), page_size=12) if top is not None else mo.md(""),
    ])
    return (roi_tab,)


@app.cell
def _(mo, root, summary, table):
    rep = table("stats/repeatability.csv")
    gage = table("stats/gage_summary.csv")
    effects = table("stats/factorial_effects.csv")
    stats_blocks = [mo.md("## Repeatability, Gage and the factorial"),
                    mo.md("This tab is the extra metrology layer. It is not one of the challenge score items. "
                          "The 50 nm Cpk limit is a comparison line chosen for the report."),
                    mo.ui.table(summary)]
    if rep is not None:
        stats_blocks += [mo.md("Trace against retrace, and acquired against processed, in nm."), mo.ui.table(rep)]
    if gage is not None:
        stats_blocks.append(mo.ui.table(gage))
    gage_chart = root / "outputs" / "figures" / "gage_methods.png"
    if gage_chart.exists():
        stats_blocks.append(mo.image(src=str(gage_chart)))
    if effects is not None:
        stats_blocks += [mo.md("Factorial effects on Brass hold-out RMSE. A is registration, B is damping, C is quadrant subset."),
                         mo.ui.table(effects.round(3))]
    stats_blocks.append(mo.md("JMP: open `open_in_jmp.jsl` from the repo root."))
    stats_tab = mo.vstack(stats_blocks)
    return (stats_tab,)


@app.cell
def _(height_tab, mo, qc_tab, reg_tab, roi_tab, stats_tab):
    mo.ui.tabs({"QC": qc_tab, "Registration": reg_tab, "Height": height_tab, "Next scan": roi_tab, "Stats": stats_tab})
    return


if __name__ == "__main__":
    app.run()
