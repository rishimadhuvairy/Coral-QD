"""Rebuild every derived table, figure, and the two-page PDF.

    python -m src.build_outputs
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from src import ingest, metrology_stats, photometric_stereo, qc_checker, register, surface_metrology
from src import correlative_planner as planner


def _save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)
    print(path.relative_to(ingest.REPO))


_HEIGHT_SHORT = {
    "AFM retrace (instrument repeatability)": "AFM retrace",
    "BSD Frankot-Chellappa (2-parameter)": "Frankot-Chellappa",
    "BSD annular integral (comparative)": "annular integral",
    "Flat surface (baseline)": "flat baseline",
    "Vendor BSD shape-from-shading (2-parameter)": "vendor SFS",
    "Vendor BSD shape-from-shading (raw um)": "vendor SFS, raw",
}


def height_bar_labels(table: pd.DataFrame) -> list[str]:
    """One short line per bar, so the category names do not overlap."""
    labels = []
    for _, row in table.iterrows():
        short = _HEIGHT_SHORT.get(str(row["method"]), str(row["method"]))
        labels.append(f"{row['sample']}, {short}")
    return labels


def figures():
    out = ingest.REPO / "outputs" / "figures"
    qc = pd.read_csv(ingest.REPO / "outputs" / "qc" / "qc_channels.csv")
    counts = qc.groupby(["sample", "status"]).size().unstack(fill_value=0)
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    counts.plot(kind="bar", stacked=True, ax=ax, color={"PASS": "#4c956c", "WARN": "#e09f3e", "QUARANTINE": "#9b2226", "FAIL": "#333333"})
    ax.set_ylabel("channels")
    ax.set_title("QC gate")
    ax.set_xlabel("")
    ax.tick_params(axis="x", rotation=0)
    _save(fig, out / "qc_status.png")

    h = pd.read_csv(ingest.REPO / "outputs" / "surface" / "height_validation_summary.csv")
    labels = height_bar_labels(h)
    colors = [{"Brass": "#1f77b4", "Polymer": "#ff7f0e"}.get(s, "#333333") for s in h["sample"]]
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    ax.barh(labels[::-1], h["rmse_nm_mean"].tolist()[::-1], color=colors[::-1])
    ax.set_xlabel("hold-out RMSE (nm)")
    ax.set_title("Height vs AFM, spatial blocks")
    ax.tick_params(axis="y", labelsize=9)
    ax.set_xlim(0, max(h["rmse_nm_mean"]) * 1.08)
    _save(fig, out / "height_rmse.png")

    g = pd.read_csv(ingest.REPO / "outputs" / "stats" / "gage_measurements.csv")
    means = g.groupby("method")["Sq_nm"].mean()
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    ax.bar(means.index, means.values, color="#1d3557")
    ax.set_ylabel("mean block Sq (nm)")
    ax.set_title("Brass roughness by method")
    _save(fig, out / "gage_methods.png")


def main() -> None:
    catalog = ingest.load_catalog()
    print("QC")
    table = qc_checker.qc_table(qc_checker.run_qc(catalog))
    (ingest.REPO / "outputs" / "qc").mkdir(parents=True, exist_ok=True)
    table.to_csv(ingest.REPO / "outputs" / "qc" / "qc_channels.csv", index=False)
    print("registration")
    register.run_all(catalog, out_dir=ingest.REPO / "outputs" / "registration")
    print("height")
    ps = photometric_stereo.run_all(catalog, out_dir=ingest.REPO / "outputs" / "surface")
    surface_metrology.run_all(catalog, ps["samples"], out_dir=ingest.REPO / "outputs" / "surface")
    print("planner")
    planner.run_all(catalog, out_dir=ingest.REPO / "outputs" / "planner")
    print("stats")
    metrology_stats.run_all(catalog, out_dir=ingest.REPO / "outputs" / "stats")
    figures()
    from report.build_pdf import build
    build()
    print("done")


if __name__ == "__main__":
    main()
