# SOP-MET-001 Rev 1.0: Correlative Microscopy Metrology Procedure

**Applies to:** This procedure covers Coral-QD running on the four Quantum Design FusionScope open-format exports: brass, PS/LDPE polymer on silicon, Nb3Sn superconducting wire, and the 15 Dec 2026 wire EDS supplement.

**Purpose:** This procedure ensures that height measurements, material calls, and next-scan recommendations come only from channels that pass the quality control gate, and that every reported number carries its measured uncertainty and limits.

**Overview:** A FusionScope combines a fast wide-view SEM and a slow nanoscale AFM inside one chamber. Images from separate sensors do not line up on stage coordinates alone, bad or uncalibrated files must be stopped before calculation, and slow AFM time should go to the highest-priority `20 x 20 um` tiles. Operators open one sample at a time in the browser workbench started by `python scripts/run_workbench.py`. The page shows the SEM frame, the AFM height, the reconstructed BSD height where four-quadrant BSD exists, and the EDS map, with the registration shift, height error, and uncertainty beside the pictures. QC failures, the unregistered `15 kV` polymer frame, and the ranked `20 x 20 um` tiles are short tables under the pictures. Wire has no four-quadrant BSD, so no wire height image is drawn. Heights stay comparative, not certified.

## 1. Pre-session checks

1. The workbench picture frames are already in `data/workbench`. Run `python scripts/download_data.py` when `data/raw` is empty and a full recompute of every channel is required, and check that all four archive digests match `data/checksums/archives.sha256`.
2. Run `python -m pytest` before reviewing or exporting results, and do not report numbers from a checkout where any test fails.
3. Read `outputs/qc/qc_package.csv` before using the data. A missing vendor `SHA256SUMS.txt` file is a known warning on the three main archives because Coral-QD checks those files against `data/checksums/files.sha256`, while the 15 Dec wire supplement manifest (`65` entries) must pass with zero mismatches and zero missing files.

## 2. Quality control gate and channel rejection rules

Run `python -m src.qc_checker` to evaluate all 111 channels. Each channel receives one status based on ten ordered rules, with status precedence `FAIL > QUARANTINE > WARN > PASS`.

| Status | Required operator action |
| --- | --- |
| `PASS` | Use the channel for the quantity described by its stored units and documented limits. |
| `WARN` | Use the channel only when the recorded warning reason is reported alongside the result. |
| `QUARANTINE` | View the channel as relative contrast only, and never compute modulus, force, or calibrated values from it. |
| `FAIL` | Exclude the channel from all analysis and plots. |

The gate runs these ten rules in order:

1. Check that the JSON sidecar parses into a known schema and declares the same pixel shape as the TIFF image.
2. Check that non-mask channels store unrescaled `float32` values rather than 8-bit or 16-bit integer rescalings.
3. Check that finite, positive micrometre-per-pixel calibration exists in X and Y, and raise a warning if pixel aspect anisotropy is above `1%` (such as `3.65%` on the `700 um` wire overview).
4. Check the NaN pixel fraction: any NaN pixel in a primary channel raises a warning, and more than `50%` NaN causes the channel to fail (stopping the two `100%` NaN brass raw files and the `51.0%` NaN wire survey frame `r00_sem_se`), while resampled derived products may contain NaN outside their valid overlap.
5. Check that the stored minimum and maximum values in the sidecar match the array values within `0.1%` of the signal range.
6. Check for signal clipping and raise a warning if more than `2%` of pixels are pinned at the minimum or maximum value (EDS maps and masks are exempt because zero counts are real data).
7. Raise a warning on partial frames whenever `actual_num_lines` is smaller than `num_lines`, catching the eight `200 um` supplement EDS frames saved with `10` of `400` lines complete.
8. Compute the scan-line streak index and Tenengrad focus sharpness, and raise a warning on primary AFM channels whose streak index is above `0.35`.
9. Quarantine every cantilever-deflection channel whenever the stored deflection sensitivity reads `Calibrated: false`.
10. Raise a warning on duplicate scan pairs whenever two primary height exports from one sample hold the same scan (`NCC > 0.95`) under different stated scan widths, catching the wire AFM file labelled `60 um` that matches the `20 um` scan (`NCC = 0.977`).

**Polymer FIRE quarantine rule:** All 10 Polymer FIRE stiffness, adhesion, and error maps are quarantined because both `package_qc.json` and `experiment_metadata.json` store deflection sensitivity as `Calibrated: false`. The 4 Polymer FIRE topography channels stay usable because topography comes from the Z scanner rather than cantilever deflection. Operators must never convert a quarantined FIRE map into MPa or nN.

## 3. Cross-modal registration

1. Resample both channels to one isotropic pixel pitch using each channel's X and Y pixel sizes, and start from the stage coordinates saved in the sidecar (`xStart`/`yStart` or `region_origin`).
2. Refine the shift from the images with masked normalized cross-correlation and sub-pixel ECC, then record the stage correction in micrometres and the combined uncertainty in nanometres in `outputs/registration/registration_pairs.csv`.
3. Never call a registration result certified. The package notes state that saved coordinates do not certify pixelwise registration, and the wire notes state that there is no metrology-grade registration claim.
4. Mark any pair whose normalized cross-correlation stays below `0.2` as `not_registrable`, and do not force a shift. On polymer, the `15 kV` SE frame stays unregistered against the `7.5 kV` SE frame (`NCC = 0.05`).
5. Check loop closure where three modalities overlap and check an independent landmark where one exists. On wire, the `20 um` AFM, `60 um` Nb EDS, and `60 um` SE loop closes within `173 nm` against a `276 nm` combined uncertainty; on brass, the dark inclusion centroid agrees within `1.52 um`.

## 4. Height reconstruction and surface metrology

1. Use AFM trace height as the comparative reference, and state clearly that heights in this dataset are comparative rather than certified height standards.
2. Compute the comparative four-quadrant BSD height map using the annular detector geometry and validate it on four non-overlapping spatial blocks with the plane removed, so training and test regions never share pixels.
3. Read `outputs/surface/bsd_reconstruction_verdict.csv` before using any BSD height map. On brass, the comparative BSD map gives `13.4 nm` mean hold-out RMSE and correlation `0.82` with `15 nm` median uncertainty (against `14.6 nm` and correlation `0.80` for the vendor gain-calibrated map), and is marked usable for relative relief. On polymer, the comparative BSD map gives `10.0 nm` mean hold-out RMSE and correlation `0.50` with `10 nm` median uncertainty (matching the vendor gain-calibrated map at `10.0 nm` and correlation `0.50`), and is marked partial for large features only, not roughness. If any future run receives a `not reliable` verdict, report AFM and the vendor shape-from-shading comparison instead, and do not report the BSD output as the measured surface.
4. Treat SEMI MF534 bow, SEMI MF1390 warp, curvature radii, and ISO 25178 areal roughness (`Sa`, `Sq`, `Sz`) in `outputs/surface/surface_metrology.csv` as comparative metrics on the field of view. Always state the field size and the `5 um` Gaussian L-filter cutoff next to `Sa`, `Sq`, and `Sz`.

## 5. Material classification and next-scan planning

1. Treat all EDS classes as relative calls, not calibrated compositions. Report net-count ratios such as `Cu/(Cu+Zn)` (`0.72` and `0.65` on brass), and never report them as weight percentages.
2. Check whether EDS responds to surface features before claiming chemical contrast. On polymer, both PS and LDPE are hydrocarbons on silicon, so EDS stays a silicon substrate signal (`r = -0.08` against BSD domains) and cannot tell the two polymers apart.
3. List every channel that supports each feature call, and keep that list on the feature row in `outputs/planner/features.csv`. A polymer bright-BSD domain is topographic and outside the AFM scan, so its row names BSD contrast and states that Si EDS does not follow the domain (`r = -0.08`). It does not list the C and Si lines. The Nb3Sn wire dataset has no four-quadrant BSD, and the Ta diffusion barrier overlaps the Si K line at `1.74 keV`, which must stay written in the class name. Do not add a polymer spectrum or a second EDS voltage. Leave `polymer_se15kv_to_se7p5kv` unregistered when its NCC is below `0.20`.
4. Pick the next `20 x 20 um` slow AFM scan from `outputs/planner/next_rois.csv`, preferring high-ranked tiles that combine image contrast and EDS class boundaries in areas that current AFM scans do not already cover.

## 6. Periodic repeatability and statistical checks

1. After every batch of AFM scans, recompute trace-versus-retrace and acquired-versus-processed differences in `outputs/stats/repeatability.csv`. The baseline brass trace-versus-retrace RMSE is `12.01 nm` (`5.22 nm` median absolute difference); investigate any brass trace-versus-retrace RMSE above `25 nm` before reporting roughness numbers.
2. Recompute the crossed Gage R&R table (`outputs/stats/gage_summary.csv`) whenever a measurement method is added or changed, and record `%GRR` and `NDC`. On brass block `Sq` across four methods, `%GRR` is `25.5%` and `NDC` is `5.35`. A `%GRR` in the `10%` to `30%` range shows moderate disagreement across the four methods, so they should not be treated as interchangeable. Whenever `%GRR` is above `30%`, report that the methods do not agree closely instead of averaging them.
3. Review the `2^3` factorial results (`outputs/stats/factorial_effects.csv`) and `Cpk` (`0.515`). The `50 nm` upper limit used for `Cpk` is a reporting limit chosen for this project, not a certified product tolerance. Do not copy that `50 nm` limit onto another instrument without setting a real engineering tolerance.

## 7. Records and archiving

Keep `outputs/qc`, `outputs/registration`, `outputs/surface`, `outputs/planner`, and `outputs/stats` together with `report/Coral-QD.pdf`. Open `open_in_jmp.jsl` from the repository root in JMP to redraw the variability chart, capability distribution, and least-squares factorial model directly from those CSV tables.
