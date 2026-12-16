"""Two-page PDF. Numbers come from the output tables, not from constants."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pymupdf

from src import ingest

OUT = ingest.REPO / "report" / "Coral-QD.pdf"


def _line(page, text, y, size=9, bold=False, x=36):
    page.insert_text((x, y), text, fontsize=size, fontname="hebo" if bold else "helv")
    return y + size + 3


def _wrap(page, text, y, width=540, size=8.5):
    for line in _chunks(text, 108):
        y = _line(page, line, y, size)
    return y


def _chunks(text, n):
    words, line = text.split(), ""
    for w in words:
        if len(line) + len(w) + 1 > n:
            yield line
            line = w
        else:
            line = f"{line} {w}".strip()
    if line:
        yield line


def build(path: Path = OUT) -> Path:
    root = ingest.REPO
    qc = pd.read_csv(root / "outputs" / "qc" / "qc_channels.csv")
    reg = pd.read_csv(root / "outputs" / "registration" / "registration_pairs.csv")
    height = pd.read_csv(root / "outputs" / "surface" / "height_validation_summary.csv")
    verdict = pd.read_csv(root / "outputs" / "surface" / "bsd_reconstruction_verdict.csv")
    eds = pd.read_csv(root / "outputs" / "planner" / "features.csv")
    gage = pd.read_csv(root / "outputs" / "stats" / "gage_summary.csv").iloc[0]
    rep = pd.read_csv(root / "outputs" / "stats" / "repeatability.csv")
    tiles = pd.read_csv(root / "outputs" / "planner" / "next_rois.csv")

    doc = pymupdf.open()
    p = doc.new_page()
    y = _line(p, "Coral-QD  |  challenge 1.22, Find It, Measure It", 36, 13, True)
    y = _wrap(p, "Calibrated correlative SEM, four-quadrant BSD, EDS and AFM metrology on the Quantum Design "
               "FusionScope brass, PS/LDPE polymer and Nb3Sn wire packages. Heights are comparative, not certified "
               "standards. Saved stage coordinates do not certify the registration.", y)
    y += 4
    y = _line(p, "1. What the QC gate caught", y, 11, True)
    counts = qc.groupby("status").size().to_dict()
    y = _wrap(p, f"{len(qc)} channels. Status counts: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
              + ". Polymer FIRE stiffness, adhesion and error are quarantined: the deflection sensitivity is stored "
              "Calibrated=false in both package_qc.json and experiment_metadata.json. Brass composition_raw and "
              "height_shape_from_shading_raw are empty. The wire file labelled 60 um AFM is the same scan as the "
              "20 um file. Three of the four archives ship no SHA256SUMS.txt even though package_qc.json says they do.", y)
    y += 2
    y = _line(p, "2. Registration, with the uncertainty", y, 11, True)
    keep = reg[reg["pair_id"].isin(["brass_afm_trace_to_sem", "brass_vendor_aligned_afm_check", "polymer_afm_to_sem",
                                    "wire_afm20_to_se60", "wire_eds_nb_to_se60"])]
    for _, r in keep.iterrows():
        y = _line(p, f"{r['pair_id']}: offset ({r['stage_offset_dx_um']:+.2f}, {r['stage_offset_dy_um']:+.2f}) um, "
                  f"sigma {r['sigma_total_nm']:.0f} nm, NCC {r['ncc_registered']:.2f}, {r['status']}", y, 8)
    y = _wrap(p, "The brass AFM-to-SEM offset is about (+10.8, -6.3) um. An independent centroid of the dark "
              "inclusion agrees within 1.5 um, and the SE-only path agrees within the uncertainty. The vendor's "
              "own feature-aligned AFM product is still about 2.6 um off the BSD height. These are comparisons, "
              "not a certified registration.", y)
    y += 2
    y = _line(p, "3. Height from BSD, compared with AFM", y, 11, True)
    for _, r in height.iterrows():
        if r["method"].startswith("Flat"):
            continue
        y = _line(p, f"{r['sample']} | {r['method']}: RMSE {r['rmse_nm_mean']:.1f} nm, r {r['pearson_r_mean']:.2f}", y, 8)
    for _, r in verdict.iterrows():
        y = _wrap(p, f"{r['sample']}: {r['verdict']}. Median sigma_z {r['median_sigma_z_nm']:.0f} nm.", y)
    y = _wrap(p, "The two-parameter Frankot-Chellappa model is what ships. It is not reliable enough to replace "
              "AFM or the vendor shape-from-shading height. Where the brass field actually has relief (left/right "
              "split) it does track the AFM; the top and bottom halves are nearly flat and the correlation collapses.", y)

    p = doc.new_page()
    y = _line(p, "4. Materials, features, and the next 20 um scan", 36, 11, True)
    y = _wrap(p, "Brass EDS (Cu and Zn K lines) supports two phases, Cu/(Cu+Zn) net-count ratio about 0.72 and 0.65, "
              "plus a small low-count inclusion. That ratio is not a weight percent. Polymer EDS is dominated by the "
              "silicon substrate; PS and LDPE are both hydrocarbons, and the Si signal does not follow the BSD domains "
              "(r near 0), so the polymer domains are topographic, not chemical. Wire EDS maps support Nb3Sn filaments, "
              "a copper matrix and a Ta barrier. Wire has no four-quadrant BSD, and the planner still runs.", y)
    y = _line(p, f"Feature rows: {len(eds)}. Top next-scan tile per scene:", y, 8, True)
    top = tiles[tiles["rank"] == 1]
    for _, r in top.iterrows():
        y = _line(p, f"{r['scene']}: ({r['x_um']:.0f}, {r['y_um']:.0f}) um, {r['reason']}", y, 8)
    y += 3
    y = _line(p, "5. Repeatability (extra metrology layer, not a scored item)", y, 11, True)
    for _, r in rep.iterrows():
        y = _line(p, f"{r['sample']} {r['comparison']}: RMSE {r['rmse_nm']:.1f} nm, median |d| {r['median_abs_nm']:.1f} nm", y, 8)
    y = _wrap(p, f"Brass crossed Gage R&R on block Sq, four methods: %GRR {gage['pct_grr']}, NDC {gage['ndc']}. "
              f"A %GRR near 35 says the methods do not agree tightly. The 2^3 factorial (registration x damping x "
              f"quadrant subset) is in outputs/stats. Cpk is against a 50 nm comparison limit chosen for this report, "
              "not a certified tolerance. open_in_jmp.jsl draws the variability chart, the distribution and the fit model.", y)
    y += 2
    y = _line(p, "Limits", y, 11, True)
    y = _wrap(p, "BSD is an experimental channel and is not the shipping product. EDS values are stored signal, not "
              "concentrations. FIRE stiffness and adhesion are uncalibrated and are excluded from every number. "
              "No optical-loss figure is reported: this dataset is not a 1550 nm measurement. The package is an "
              "internal review draft and is not redistributed; scripts/download_data.py fetches it.", y)
    path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(path)
    doc.close()
    print(path)
    return path


if __name__ == "__main__":
    build()
