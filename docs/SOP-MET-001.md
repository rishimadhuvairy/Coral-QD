# SOP-MET-001 Rev 1.0

## Correlative microscopy metrology: ingest, QC, registration, height, next scan

**Applies to:** Coral-QD on the Quantum Design FusionScope open-format exports (brass, polymer, Nb3Sn wire, and the 15 Dec 2026 wire EDS supplement).

**Purpose:** Make a height, a material call, or a next-scan recommendation only from channels that passed the gate, and record the uncertainty with the number.

### 1. Before a session

1. Run `python scripts/download_data.py` if `data/raw` is empty. Confirm all four archive checksums match `data/checksums/archives.sha256`.
2. Run `python -m pytest`. Do not report numbers from a tree whose tests fail.
3. Read `outputs/qc/qc_package.csv`. A missing vendor `SHA256SUMS.txt` is a known warning on three archives. The supplement manifest must pass.

### 2. QC rejection rules

Run `python -m src.qc_checker`. A channel is usable according to its one status.

| Status | What to do |
| --- | --- |
| PASS | Usable for the quantity its units describe. |
| WARN | Usable, and the reason is reported with the result. |
| QUARANTINE | Viewable as relative contrast only. No modulus, force, or calibrated value. |
| FAIL | Do not use. |

Current rejection rules, in order: shape mismatch, non-float32 data, missing micrometre calibration, NaN fraction, stored-range mismatch, clipping, a partial frame (`actual_num_lines` below `num_lines`), scan-line streaks, an uncalibrated deflection sensitivity, and a scan exported twice under two widths.

Polymer FIRE stiffness, adhesion and error are quarantined. Both `package_qc.json` and the experiment metadata store the deflection sensitivity as `Calibrated: false`. FIRE topography comes from the Z scanner and is kept. Do not convert a quarantined map to MPa or nN.

### 3. Registration

1. Start from the stage coordinates in the sidecar (`xStart`/`yStart` or `region_origin`).
2. Refine with the image. Record the correction in micrometres and the uncertainty in nanometres.
3. Do not call the result certified. The package says saved coordinates do not certify pixel registration, and the wire notes say there is no metrology-grade registration claim.
4. A pair whose normalized correlation stays below 0.2 is reported as not registrable. Do not force a shift.
5. Check closure where three modalities overlap (wire AFM, EDS, SE) and an independent landmark where one exists (brass inclusion).

### 4. Height

1. AFM trace is the reference for a comparison. It is not a certified height standard.
2. BSD height uses the four quadrants, Frankot-Chellappa integration, and two fitted numbers (gain and offset). The fit is checked on spatial blocks that do not share pixels.
3. If the verdict in `outputs/surface/bsd_reconstruction_verdict.csv` says the reconstruction is not reliable, report the vendor shape-from-shading comparison and the AFM, and do not quote the BSD height as the surface.
4. Bow, warp and ISO 25178 parameters are comparative metrics on the field of view. State the field size and the L-filter (5 um) next to Sa, Sq and Sz.

### 5. Materials and the next scan

1. EDS classes are relative. Report a net-count ratio, not a weight percent.
2. Say which channels support the call. If a channel is absent, say so. Wire has no four-quadrant BSD.
3. Recommend the next 20 x 20 um scan from the ranked tile table. Prefer a tile the current AFM does not already cover.

### 6. Repeatability, on a schedule

1. After a set of AFM scans, recompute trace against retrace (`outputs/stats/repeatability.csv`). Investigate a brass trace/retrace RMSE above 25 nm before quoting roughness.
2. Recompute the crossed Gage table when a method is added. Record %GRR and NDC. A %GRR above 30 means the methods do not agree tightly; say that rather than averaging them.
3. The 50 nm line used for Cpk is a comparison limit for this report, not a product tolerance. Do not copy it onto another instrument without setting a real tolerance.

### 7. Records

Keep `outputs/qc`, `outputs/registration`, `outputs/surface`, `outputs/planner` and `outputs/stats` with the report PDF. The JMP script `open_in_jmp.jsl` redraws the variability chart, the distribution and the factorial model from those tables.
