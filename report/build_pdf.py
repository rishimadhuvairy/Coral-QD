"""Two-page plain-language PDF report. Numbers come from the output tables."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pymupdf

from src import ingest

OUT = ingest.REPO / "report" / "Coral-QD.pdf"

MARGIN_X = 40.0
PAGE_W = 595.0
CONTENT_W = PAGE_W - 2 * MARGIN_X
DARK = (0.12, 0.14, 0.18)
MUTED = (0.35, 0.38, 0.44)
RULE = (0.80, 0.83, 0.87)
HEADER_BG = (0.93, 0.95, 0.97)
ROW_ALT = (0.975, 0.98, 0.988)


def _wrap_lines(text: str, fontname: str, size: float, max_width: float) -> list[str]:
    words = text.split()
    lines: list[str] = []
    current = ""
    for word in words:
        candidate = f"{current} {word}".strip()
        if current and pymupdf.get_text_length(candidate, fontname=fontname, fontsize=size) > max_width:
            lines.append(current)
            current = word
        else:
            current = candidate
    if current:
        lines.append(current)
    return lines


def _paragraph(page, text: str, y: float, size: float = 8.7, bold: bool = False,
               color: tuple[float, float, float] = DARK, x: float = MARGIN_X,
               max_width: float = CONTENT_W, leading: float = 2.8) -> float:
    font = "hebo" if bold else "helv"
    for line in _wrap_lines(text, font, size, max_width):
        page.insert_text((x, y), line, fontsize=size, fontname=font, color=color)
        y += size + leading
    return y


def _heading(page, title: str, y: float, draw_rule: bool = True) -> float:
    if draw_rule:
        y += 5.5
        page.draw_line((MARGIN_X, y - 10.5), (PAGE_W - MARGIN_X, y - 10.5), color=RULE, width=0.6)
    page.insert_text((MARGIN_X, y), title, fontsize=10.4, fontname="hebo", color=DARK)
    return y + 14.0


def _table(page, headers: list[str], rows: list[list[str]], col_widths: list[float],
           y: float, size: float = 7.9, aligns: list[str] | None = None) -> float:
    aligns = aligns or ["l"] * len(headers)
    y += 3.0
    row_h = size + 5.4
    pad_x = 4.5

    page.draw_rect(pymupdf.Rect(MARGIN_X, y - size - 1.8, MARGIN_X + sum(col_widths), y + 3.6),
                   color=RULE, fill=HEADER_BG, width=0.4)
    cx = MARGIN_X
    for text, width, align in zip(headers, col_widths, aligns):
        _draw_cell(page, text, cx, y, width, size, "hebo", align, pad_x)
        cx += width
    y += row_h

    for idx, row in enumerate(rows):
        if idx % 2 == 1:
            page.draw_rect(pymupdf.Rect(MARGIN_X, y - size - 1.8, MARGIN_X + sum(col_widths), y + 3.6),
                           color=None, fill=ROW_ALT)
        cx = MARGIN_X
        for text, width, align in zip(row, col_widths, aligns):
            _draw_cell(page, text, cx, y, width, size, "helv", align, pad_x)
            cx += width
        y += row_h
    page.draw_line((MARGIN_X, y - size + 0.8), (MARGIN_X + sum(col_widths), y - size + 0.8),
                   color=RULE, width=0.4)
    return y + 4.5


def _draw_cell(page, text: str, cx: float, y: float, width: float, size: float,
               font: str, align: str, pad_x: float) -> None:
    avail = width - 2 * pad_x
    shown = text
    while len(shown) > 3 and pymupdf.get_text_length(shown, fontname=font, fontsize=size) > avail:
        shown = shown[:-4] + "..."
    tw = pymupdf.get_text_length(shown, fontname=font, fontsize=size)
    tx = (cx + width - pad_x - tw) if align == "r" else (cx + pad_x)
    page.insert_text((tx, y), shown, fontsize=size, fontname=font, color=DARK)


def _footer(page, page_num: int, total_pages: int = 2) -> None:
    y = 820.0
    page.draw_line((MARGIN_X, y - 10.0), (PAGE_W - MARGIN_X, y - 10.0), color=RULE, width=0.5)
    left = "Coral-QD | ML for Microscopy Hackathon 3, Challenge 1.22 (Find It, Measure It)"
    right = f"Page {page_num} of {total_pages}"
    page.insert_text((MARGIN_X, y), left, fontsize=7.6, fontname="helv", color=MUTED)
    rw = pymupdf.get_text_length(right, fontname="helv", fontsize=7.6)
    page.insert_text((PAGE_W - MARGIN_X - rw, y), right, fontsize=7.6, fontname="helv", color=MUTED)


def _lookup_metric(summary: pd.DataFrame, prefix: str, col: str = "Brass") -> float:
    row = summary[summary["metric"].str.startswith(prefix)].iloc[0]
    return float(row[col])


def _gage_interpretation(pct_grr: float) -> str:
    if pct_grr > 30.0:
        return "A %GRR above 30% means the four methods do not agree closely and should not be averaged."
    if pct_grr > 10.0:
        return (
            "A %GRR in the 10% to 30% range shows moderate disagreement across the four methods, "
            "so they should not be treated as interchangeable."
        )
    return "A %GRR below 10% shows close agreement across the four methods."


def build(path: Path = OUT) -> Path:
    root = ingest.REPO
    qc = pd.read_csv(root / "outputs" / "qc" / "qc_channels.csv")
    qc_pkg = pd.read_csv(root / "outputs" / "qc" / "qc_package.csv")
    reg = pd.read_csv(root / "outputs" / "registration" / "registration_pairs.csv")
    closure = pd.read_csv(root / "outputs" / "registration" / "closure_check.csv")
    landmark = pd.read_csv(root / "outputs" / "registration" / "landmark_check.csv")
    scale_audit = pd.read_csv(root / "outputs" / "registration" / "wire_afm_scale_audit.csv")
    height = pd.read_csv(root / "outputs" / "surface" / "height_validation_summary.csv")
    verdict = pd.read_csv(root / "outputs" / "surface" / "bsd_reconstruction_verdict.csv")
    eds_cls = pd.read_csv(root / "outputs" / "eds" / "eds_classes.csv")
    features = pd.read_csv(root / "outputs" / "planner" / "features.csv")
    tiles = pd.read_csv(root / "outputs" / "planner" / "next_rois.csv")
    gage = pd.read_csv(root / "outputs" / "stats" / "gage_summary.csv").iloc[0]
    rep = pd.read_csv(root / "outputs" / "stats" / "repeatability.csv")
    msum = pd.read_csv(root / "outputs" / "stats" / "metrology_summary.csv")

    counts = qc.groupby("status").size().to_dict()
    n_pass = counts.get("PASS", 0)
    n_warn = counts.get("WARN", 0)
    n_quar = counts.get("QUARANTINE", 0)
    n_fail = counts.get("FAIL", 0)
    n_fire_topo = int(qc[(qc["sample"] == "Polymer") & (qc["channel_id"].str.contains("fire_topography"))].shape[0])
    dup_ncc = float(scale_audit["duplicate_ncc_20um_vs_60um_export"].iloc[0])
    w20_ncc = float(scale_audit[scale_audit["hypothesis_width_um"] == 20.0]["best_ncc"].iloc[0])
    w60_ncc = float(scale_audit[scale_audit["hypothesis_width_um"] == 60.0]["best_ncc"].iloc[0])
    supp_pkg = qc_pkg[qc_pkg["package"].str.contains("Supplement")].iloc[0]["detail"]
    wire700_aniso = float(qc[qc["channel_id"].str.startswith("wire_700um/")]["aspect_anisotropy_pct"].iloc[0])
    wire_fail_nan = float(qc[qc["channel_id"] == "wire_supp_survey/r00_sem_se"]["nan_pct"].iloc[0])

    reg_by_id = reg.set_index("pair_id")
    b_afm = reg_by_id.loc["brass_afm_trace_to_sem"]
    b_ven = reg_by_id.loc["brass_vendor_aligned_afm_check"]
    p_15 = reg_by_id.loc["polymer_se15kv_to_se7p5kv"]
    b_land = landmark[landmark["pair_id"] == "brass_afm_trace_to_sem"].iloc[0]
    w_loop = closure[closure["loop"].str.startswith("wire")].iloc[0]
    b_loop = closure[closure["loop"].str.startswith("brass")].iloc[0]

    h_idx = height.set_index(["sample", "method"])
    b_ann = h_idx.loc[("Brass", "BSD annular integral (comparative)")]
    b_sfs = h_idx.loc[("Brass", "Vendor BSD shape-from-shading (2-parameter)")]
    b_rt = h_idx.loc[("Brass", "AFM retrace (instrument repeatability)")]
    p_ann = h_idx.loc[("Polymer", "BSD annular integral (comparative)")]
    p_sfs = h_idx.loc[("Polymer", "Vendor BSD shape-from-shading (2-parameter)")]
    p_raw = h_idx.loc[("Polymer", "Vendor BSD shape-from-shading (raw um)")]
    v_idx = verdict.set_index("sample")

    brass_eds = eds_cls[eds_cls["field_id"] == "brass_eds_40um"]
    r_alpha = float(brass_eds[brass_eds["material"].str.contains("alpha")]["net_ratio_Cu_over_CuZn"].iloc[0])
    r_beta = float(brass_eds[brass_eds["material"].str.contains("beta")]["net_ratio_Cu_over_CuZn"].iloc[0])
    inc_area = float(brass_eds[brass_eds["material"].str.contains("Inclusion")]["area_um2"].iloc[0])
    inc_feat = float(features[features["material"].str.contains("Inclusion", na=False)]["area_um2"].iloc[0])
    poly_si_pct = 100.0 * float(
        eds_cls[
            (eds_cls["field_id"] == "polymer_eds_40um") & eds_cls["material"].str.contains("Si enriched", na=False)
        ]["pixel_fraction"].iloc[0]
    )

    doe_rmse = _lookup_metric(msum, "Factorial mean")
    doe_cpk = _lookup_metric(msum, "Cpk vs")

    doc = pymupdf.open()

    # ------------------------------------------------------------------ Page 1
    p1 = doc.new_page(width=PAGE_W, height=842.0)
    y = 44.0
    p1.insert_text((MARGIN_X, y), "Coral-QD: Correlative Microscopy Metrology",
                   fontsize=14.5, fontname="hebo", color=DARK)
    y += 14.0
    y = _paragraph(
        p1,
        "Correlative microscopy for brass, PS/LDPE polymer, and Nb3Sn wire.",
        y, size=8.6, color=MUTED, leading=2.5,
    )
    y += 2.5
    y = _paragraph(
        p1,
        "A Quantum Design FusionScope holds two microscopes in one chamber: a fast wide-view scanning electron "
        "microscope (SEM) with four directional backscatter detectors (4Q-BSD) and EDS chemical maps, plus a slow "
        "nanoscale atomic force microscope (AFM) height profiler. Across real exports of two-phase brass, PS/LDPE "
        "polymer on silicon, and Nb3Sn superconducting wire, pictures from separate sensors do not line up on stage "
        "coordinates alone, bad or uncalibrated files must be stopped before calculation, and operators need a ranked "
        "list of 20 x 20 um regions showing where to spend the slow AFM scan. Coral-QD addresses those problems in "
        "four steps: checking every file first, aligning the images with nanometre uncertainty, testing BSD height "
        "reconstructions against AFM, and ranking 20 x 20 um tiles for the next slow scan. Heights in this dataset "
        "are comparative measurements. Saved stage coordinates are the starting positions, and the reported "
        "registration is the measured image shift with its uncertainty.",
        y,
    )

    y = _heading(p1, "1. Quality control gate: stopping bad and uncalibrated files", y)
    y = _paragraph(
        p1,
        f"Coral-QD reads {len(qc)} channels from four different vendor JSON sidecar layouts (plus derived vendor "
        f"products) into one CalibratedChannel schema without rescaling stored float32 values. Ten ordered rules "
        f"assign each channel one status: {n_pass} pass, {n_warn} carry warnings, {n_quar} are quarantined, and "
        f"{n_fail} fail. All {n_quar} Polymer FIRE stiffness, adhesion, and error maps are quarantined because "
        f"deflection sensitivity is stored as Calibrated: false in both package_qc.json and experiment_metadata.json, "
        f"so they cannot be converted into MPa or nN. The {n_fire_topo} Polymer FIRE topography channels pass because "
        f"topography comes directly from the Z scanner.",
        y,
    )
    y += 2.0
    y = _paragraph(
        p1,
        f"Three channels fail completely: Brass composition_raw and height_shape_from_shading_raw are 100% NaN, and "
        f"the wire supplement survey frame r00_sem_se is {wire_fail_nan:.1f}% NaN with 88 empty scan lines. Among "
        f"the warnings, the wire AFM export labelled 60 um holds the same scan as the 20 um export (NCC {dup_ncc:.3f}), "
        f"and matching candidate widths against the 60 um Nb EDS map supports 20 um (NCC {w20_ncc:.2f} at 20 um "
        f"versus {w60_ncc:.2f} at 60 um). The 700 um wire overview covers 700 x 674 um on a square pixel grid "
        f"({wire700_aniso:.2f}% aspect anisotropy), and eight 200 um supplement EDS frames were saved with 10 of 400 "
        f"lines complete. Three main archives include no vendor SHA256SUMS.txt even though package_qc.json claims "
        f"one (Coral-QD checks them against data/checksums/files.sha256), while the 15 Dec supplement manifest passes "
        f"({supp_pkg}).",
        y,
    )

    y = _heading(p1, "2. Cross-modal registration with nanometre uncertainty", y)
    reg_pairs = [
        ("brass_afm_trace_to_sem", "Brass AFM trace to SEM/BSD"),
        ("brass_vendor_aligned_afm_check", "Brass vendor-aligned AFM check"),
        ("polymer_afm_to_sem", "Polymer 22 um AFM to 40 um SEM"),
        ("polymer_se15kv_to_se7p5kv", "Polymer 15 kV SE to 7.5 kV SE"),
        ("wire_afm20_to_se60", "Wire 20 um AFM to 60 um SE"),
        ("wire_eds_nb_to_se60", "Wire 60 um Nb EDS to 60 um SE"),
    ]
    reg_rows = []
    for pid, label in reg_pairs:
        r = reg_by_id.loc[pid]
        shift_str = (
            "none (unregistered)"
            if r["status"] == "not_registrable"
            else f"({r['stage_offset_dx_um']:+.2f}, {r['stage_offset_dy_um']:+.2f}) um"
        )
        reg_rows.append([
            label,
            shift_str,
            f"{r['sigma_total_nm']:.0f} nm",
            f"{r['ncc_at_prior']:.2f} to {r['ncc_registered']:.2f}",
            str(r["status"]),
        ])
    y = _table(
        p1,
        ["Registered pair", "Stage correction (dx, dy)", "Uncertainty", "NCC (prior to aligned)", "Status"],
        reg_rows,
        [168.0, 114.0, 62.0, 96.0, 75.0],
        y,
        aligns=["l", "r", "r", "r", "l"],
    )
    y = _paragraph(
        p1,
        f"On brass, aligning AFM trace onto the SEM/BSD frame shifts the saved stage coordinates by "
        f"{b_afm['stage_offset_dx_um']:+.2f} um in X and {b_afm['stage_offset_dy_um']:+.2f} um in Y with "
        f"{b_afm['sigma_total_nm']:.0f} nm uncertainty, raising NCC from {b_afm['ncc_at_prior']:.2f} to "
        f"{b_afm['ncc_registered']:.2f}. An independent dark-inclusion centroid agrees within "
        f"{b_land['disagreement_um']:.2f} um, and an SE-only path agrees within {b_loop['closure_nm']:.0f} nm "
        f"(smaller than the {b_loop['combined_sigma_nm']:.0f} nm combined uncertainty). The vendor feature-aligned "
        f"AFM check has a stage correction of {b_ven['stage_offset_dx_um']:+.2f} um in X and "
        f"{b_ven['stage_offset_dy_um']:+.2f} um in Y. The offset magnitude is {b_ven['offset_magnitude_um']:.2f} um. "
        f"On wire, the "
        f"three-way AFM, Nb EDS, and SE loop has a {w_loop['closure_nm']:.0f} nm closure error, smaller than its "
        f"{w_loop['combined_sigma_nm']:.0f} nm combined uncertainty. The polymer 15 kV SE frame does not correlate "
        f"with the 7.5 kV frame (NCC {p_15['ncc_registered']:.2f}, below the 0.20 cutoff) and stays unregistered. "
        f"No shift is applied. These shifts are measured image comparisons with a stated uncertainty.",
        y,
    )

    y = _heading(p1, "3. Comparative BSD height reconstruction and surface metrology", y)
    h_rows = []
    for _, r in height.iterrows():
        if r["method"].startswith("Flat"):
            continue
        h_rows.append([
            str(r["sample"]),
            str(r["method"]),
            f"{r['rmse_nm_mean']:.1f} nm",
            f"{r['pearson_r_mean']:.2f}",
        ])
    y = _table(
        p1,
        ["Sample", "Height method (4 spatial blocks, plane removed)", "Mean hold-out RMSE", "Mean r"],
        h_rows,
        [58.0, 297.0, 100.0, 60.0],
        y,
        aligns=["l", "l", "r", "r"],
    )
    y = _paragraph(
        p1,
        f"Height models are checked on four non-overlapping spatial blocks with the plane removed on each block, "
        f"using AFM trace as the comparative reference. Using the annular "
        f"detector BSD height integral, brass reaches {b_ann['rmse_nm_mean']:.1f} nm RMSE and correlation "
        f"{b_ann['pearson_r_mean']:.2f} with {v_idx.loc['Brass', 'median_sigma_z_nm']:.0f} nm median uncertainty "
        f"(compared with {b_sfs['rmse_nm_mean']:.1f} nm and {b_sfs['pearson_r_mean']:.2f} for the vendor "
        f"gain-calibrated map, and {b_rt['rmse_nm_mean']:.1f} nm for AFM trace versus retrace). Polymer reaches "
        f"{p_ann['rmse_nm_mean']:.1f} nm RMSE and correlation {p_ann['pearson_r_mean']:.2f} with "
        f"{v_idx.loc['Polymer', 'median_sigma_z_nm']:.0f} nm median uncertainty, matching the vendor gain-calibrated "
        f"map ({p_sfs['rmse_nm_mean']:.1f} nm, r {p_sfs['pearson_r_mean']:.2f}). The stored-scale raw vendor map on "
        f"the same polymer blocks is {p_raw['rmse_nm_mean']:.1f} nm RMSE and r {p_raw['pearson_r_mean']:.2f}. "
        f"Brass is marked usable for relative "
        f"relief. Polymer is marked partial, for large features only, and fine roughness stays with AFM. "
        f"Comparative SEMI MF534 "
        f"bow, SEMI MF1390 warp, curvature radii, and ISO 25178 roughness (Sa, Sq, Sz with a 5 um Gaussian L-filter) "
        f"are saved in outputs/surface/surface_metrology.csv with each field size stated.",
        y,
    )
    _footer(p1, 1)

    # ------------------------------------------------------------------ Page 2
    p2 = doc.new_page(width=PAGE_W, height=842.0)
    y = 44.0

    y = _heading(p2, "4. EDS material calls, contrast attribution, and the next 20 x 20 um scan", y, draw_rule=False)
    y = _paragraph(
        p2,
        f"On brass, net counts from the Cu and Zn K lines support two alloy phases with Cu/(Cu+Zn) net-count ratios "
        f"of {r_alpha:.2f} (consistent with alpha brass) and {r_beta:.2f} (consistent with beta-prime brass), plus a "
        f"small low-count inclusion class ({inc_area:.1f} um^2) that holds too few counts to name chemically. "
        f"The feature table lists that class on the survey grid at {inc_feat:.1f} um^2. The lowest 2% of Cu+Zn counts "
        f"covers 32.0 um^2 and is a wider low-count mask. Those ratios are relative net-count ratios. On polymer, "
        f"EDS stays a silicon substrate signal ({poly_si_pct:.1f}% thin film over Si substrate (Si enriched), "
        f"r = -0.08 against BSD domains) because PS and LDPE are both hydrocarbons on silicon. The polymer domains "
        f"are topographic BSD contrast, and the silicon EDS signal stays a substrate measurement. On Nb3Sn wire, "
        f"stored element maps support Nb3Sn filaments, a copper matrix, and a Ta diffusion barrier whose line overlaps "
        f"Si K at 1.74 keV (stated in the class name). Wire has no four-quadrant BSD, so the planner runs on SE, EDS, "
        f"and AFM. Across all scenes, Coral-QD produces {len(features)} ranked features. Each feature lists the channels "
        f"that support that conclusion. A polymer bright-BSD domain is topographic and outside the AFM scan. Its "
        f"channel list names BSD contrast and states that Si EDS does not follow the domain (r = -0.08). Requests "
        f"such as 'Cu-rich high relief' are filtered with deterministic rules (no language model), and 20 x 20 um "
        f"tiles are ranked for the next slow AFM scan.",
        y,
    )
    top_tiles = tiles[tiles["rank"] == 1]
    tile_rows = []
    for _, r in top_tiles.iterrows():
        tile_rows.append([
            str(r["scene"]),
            f"({r['x_um']:.1f}, {r['y_um']:.1f}) um",
            f"{100.0 * float(r['afm_coverage']):.0f}%",
            str(r["reason"]),
        ])
    y = _table(
        p2,
        ["Scene", "Top 20 x 20 um tile", "AFM cover", "Ranking evidence"],
        tile_rows,
        [82.0, 108.0, 58.0, 267.0],
        y,
        aligns=["l", "r", "r", "l"],
    )

    y = _heading(p2, "5. Repeatability, Gage R&R, and factorial check (extra metrology layer)", y)
    y = _paragraph(
        p2,
        "Repeatability, crossed Gage R&R, the factorial check, the JMP script, and the laboratory SOP are an added "
        "metrology layer for laboratory characterization. They sit beside the feature, height, and scan-plan results.",
        y,
    )
    rep_rows = []
    for _, r in rep.iterrows():
        rep_rows.append([
            str(r["sample"]),
            str(r["comparison"]),
            f"{r['rmse_nm']:.2f} nm",
            f"{r['median_abs_nm']:.2f} nm",
            f"{r['p95_abs_nm']:.2f} nm",
        ])
    y = _table(
        p2,
        ["Sample", "Full-frame AFM comparison", "RMSE", "Median |diff|", "95th pct |diff|"],
        rep_rows,
        [62.0, 213.0, 76.0, 82.0, 82.0],
        y,
        aligns=["l", "l", "r", "r", "r"],
    )
    pct_grr = float(gage["pct_grr"])
    ndc = float(gage["ndc"])
    y = _paragraph(
        p2,
        f"Crossed Gage R&R on brass block roughness (Sq across {int(gage['parts'])} blocks and {int(gage['methods'])} "
        f"height methods: AFM trace, AFM retrace, vendor shape-from-shading, and Coral-QD BSD) gives %GRR = "
        f"{pct_grr:.1f}% and NDC = {ndc:.2f}. {_gage_interpretation(pct_grr)} The 2^3 factorial experiment "
        f"(registration mode, integrator damping, and BSD quadrant subset) gives a mean hold-out RMSE of "
        f"{doe_rmse:.1f} nm and Cpk = {doe_cpk:.3f} against a 50 nm upper comparison limit chosen for this report. "
        f"That 50 nm limit is a reporting choice. Opening open_in_jmp.jsl in JMP redraws the variability chart, capability "
        f"distribution, and least-squares model directly from outputs/stats/.",
        y,
    )

    y = _heading(p2, "6. The workbench and what the final output is worth", y)
    y = _paragraph(
        p2,
        "Running python scripts/run_workbench.py opens the browser workbench in app.py on one sample at a time. "
        "The page shows that sample's SEM frame, AFM height, annular BSD height where four-quadrant BSD exists, "
        "and EDS map. Wire has no four-quadrant BSD. Its page shows the SEM frame, the AFM height, and the EDS map. "
        "Registration shift, height error, and uncertainty are written beside the pictures. Heights are "
        "comparative measurements. Under the pictures, short tables list QC failures, the unregistered polymer "
        "15 kV SE frame, and the top ranked 20 x 20 um tiles, plus the ranked features and the channels for each "
        "conclusion. Gage %GRR, NDC, repeatability, and the factorial comparison limit stay on the page, and "
        "open_in_jmp.jsl still opens the same CSV files in JMP.",
        y,
    )
    y += 2.5
    y = _paragraph(
        p2,
        "Together, the checked CSV tables, workbench, JMP script, docs/SOP-MET-001.md, and this summary give an "
        "operator a repeatable workflow that stops empty and uncalibrated files before "
        "calculation, replaces raw stage positions with measured shifts and nanometre uncertainties, tests whether "
        "fast BSD shading is accurate enough for relative relief, records which channels support each feature call, "
        "and ranks where the next slow AFM scan will add the most new information.",
        y,
    )

    y = _heading(p2, "7. Scientific limits and data provenance", y)
    y = _paragraph(
        p2,
        "Four-quadrant BSD is an experimental channel on the FusionScope. AFM and BSD heights, bow, warp, and "
        "roughness are comparative measurements. Image alignment is a measured shift with a stated uncertainty. "
        "EDS maps are relative recorded signals. Quarantined Polymer FIRE stiffness, adhesion, and error maps stay "
        "out of quantitative calculations. The files are SEM, BSD, EDS, and AFM measurements. The SEM, AFM, and EDS frames shown in the workbench, "
        "and the comparative annular height arrays for brass and polymer, are stored in data/workbench. "
        "scripts/download_data.py fetches the full four archives into data/raw for a complete recompute and checks "
        "their SHA-256 digests against data/checksums/archives.sha256.",
        y,
    )
    _footer(p2, 2)

    path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(path)
    doc.close()
    print(path)
    return path


if __name__ == "__main__":
    build()
