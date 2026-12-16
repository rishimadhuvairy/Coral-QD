# Coral-QD

Coral-QD is a calibrated Python microscopy pipeline and browser workbench built for ML for Microscopy Hackathon 3, Challenge 1.22 (*Find It, Measure It*). It processes Quantum Design FusionScope data from three real samples: two-phase brass, phase-separated PS/LDPE polymer on silicon, and Nb3Sn superconducting wire.

## The problem

A Quantum Design FusionScope holds two microscopes in one chamber. The scanning electron microscope (SEM) is fast and images a wide area, using four directional backscatter detectors (4Q-BSD) and energy-dispersive X-ray spectroscopy (EDS) chemical maps. The atomic force microscope (AFM) measures nanoscale surface height, but it is slow and covers a smaller area.

Working with these exports creates three practical problems for an operator:

1. **Pictures do not line up.** Images from SEM, BSD, EDS, and AFM come from different sensors and stage moves, so their saved stage coordinates do not line up pixel for pixel.
2. **Bad files must be stopped.** The raw archives use four different JSON metadata layouts and contain empty NaN images, unfinished frames, duplicate scans with conflicting widths, and uncalibrated channels that must be blocked before anyone calculates numbers from them.
3. **Slow scans need a plan.** Because an AFM scan takes much longer than an SEM image, the operator needs a ranked list of `20 x 20 um` regions showing where to spend the slow scan.

Coral-QD addresses those problems in four steps: checking every file first, aligning the images with a stated uncertainty in nanometres, testing BSD height reconstructions against AFM, and producing a ranked list of features and `20 x 20 um` tiles.

Two dataset limits apply to every number in this repository. Heights in these files are comparative measurements, not certified height standards. Saved stage coordinates give starting positions and do not certify pixel-level registration. Both limits come from the dataset authors, and all results below follow them.

## How to run it

Run these four commands from the repository root to set up Python, download the four Quantum Design archives (about 846 MB total), and start the workbench.

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/download_data.py
.venv/bin/python scripts/run_workbench.py
```

The last command builds any missing CSV tables and opens the marimo workbench in a browser at <http://127.0.0.1:8765>. Add `--rebuild` to recompute every table from the raw files. Run `python -m pytest` to run the test suite against the real microscopy files.

## What the five workbench tabs do

The workbench in `app.py` puts the pipeline outputs into five tabs.

1. **QC:** This tab lists all 111 channels with dropdown filters for sample (`All`, `Brass`, `Polymer`, `Wire`) and status (`PASS`, `WARN`, `QUARANTINE`, `FAIL`). Each row shows the modality, pixel size in X and Y (`um_per_px_x`, `um_per_px_y`), pixel aspect anisotropy percentage, NaN percentage, and the rule reasons behind every warning, quarantine, or failure.
2. **Registration:** This tab lists every image pair with the measured stage correction in micrometres (`stage_offset_dx_um`, `stage_offset_dy_um`), the combined uncertainty in nanometres (`sigma_total_nm`), and the normalized cross-correlation before and after alignment (`ncc_at_prior`, `ncc_registered`). Pairs that do not match are marked `low_confidence` or `not_registrable` instead of receiving a forced shift.
3. **Height:** This tab displays the spatial-block hold-out RMSE comparison against AFM, the reliability verdict for the two-parameter BSD height model, the height RMSE chart (`outputs/figures/height_rmse.png`), and the comparative surface table reporting SEMI MF534 bow, SEMI MF1390 warp, and ISO 25178 areal roughness (`Sa`, `Sq`, `Sz`).
4. **Next scan:** This tab includes a deterministic feature query box (pre-filled with `Cu-rich high relief`, using no language model), lists every matching feature with its contrast mechanism and supporting channels, and shows the top three ranked `20 x 20 um` scan tiles per scene so an operator can pick where to run the next slow AFM scan.
5. **Stats:** This tab shows the extra metrology layer, which is not part of the official hackathon scoring criteria. It holds the metrology summary table, AFM trace-versus-retrace and acquired-versus-processed repeatability in nanometres, the crossed Gage R&R summary and chart (`outputs/figures/gage_methods.png`), the `2^3` factorial effects table on brass hold-out RMSE, and the instruction to open `open_in_jmp.jsl` in JMP.

## What the final output is worth

Running Coral-QD gives an operator, hackathon judge, or packaging engineer checked CSV tables, calibrated plots, a two-page PDF summary (`report/Coral-QD.pdf`), a JMP script (`open_in_jmp.jsl`), and a laboratory SOP (`docs/SOP-MET-001.md`). Together, those outputs stop empty and uncalibrated files from entering calculations, replace raw stage coordinates with measured image shifts and nanometre uncertainty estimates, test whether fast BSD shading is accurate enough to replace AFM, record which channels support each feature call, and rank where the next slow `20 x 20 um` AFM scan will add the most new information.

The outputs are also clear about what they cannot certify. They do not turn comparative AFM or BSD heights into certified standards, they do not certify pixel registration, they do not turn relative EDS counts into calibrated weight percentages, they do not read calibrated modulus or force from quarantined FIRE maps, and they do not treat the `50 nm` reporting limit for `Cpk` as a certified product tolerance.

## How Coral-QD answers the official challenge

The official Challenge 1.22 evaluation scores feature detection and segmentation, EDS-supported material classification, agreement of predicted surface geometry with AFM, cross-modal reasoning, efficient measurement plans, and uncertainty. Coral-QD completes all four challenge tasks across all three samples with one shared codebase.

| Challenge task | Module | Outcome |
| --- | --- | --- |
| Explain the image contrast | `src/correlative_planner.py` | Each feature is labelled as chemical, topographic, uncalibrated mechanical, mixed, or no single dominant contrast, with every supporting channel named. Polymer domains are topographic because polymer EDS records the silicon substrate and does not follow those domains. |
| Predict surface height from BSD | `src/photometric_stereo.py` | Four BSD quadrants are integrated with the Frankot-Chellappa method and two fitted numbers (gain and offset), then tested on non-overlapping spatial blocks against AFM and against the vendor shape-from-shading height. |
| Find features and rank the next scan | `src/eds_classifier.py`, `src/correlative_planner.py` | The pipeline outputs 46 attributed features and ranked `20 x 20 um` tiles across all scenes. The query box filters requests such as `"Cu-rich high relief"` with deterministic rules and no language model. |
| Transfer across samples | Shared pipeline in `src/` | The same code runs on brass, polymer on silicon, and Nb3Sn wire, including the wire path that uses SE, EDS, and AFM without four-quadrant BSD. |

## Engineering deliverables

The table below links to the main Python modules, the JMP script, and the laboratory procedure.

| Deliverable | File | Purpose |
| --- | --- | --- |
| Quality control gate | [`src/qc_checker.py`](src/qc_checker.py) | Checks all 111 channels and four packages against ten ordered rules and stops empty or uncalibrated channels. |
| Cross-modal registration | [`src/register.py`](src/register.py) | Aligns SEM, BSD, EDS, and AFM channels to sub-pixel precision from stage priors and reports uncertainty in nanometres. |
| Surface metrology | [`src/surface_metrology.py`](src/surface_metrology.py) | Computes comparative SEMI MF534 bow, SEMI MF1390 warp, curvature radii, and ISO 25178 areal roughness with a `5 um` L-filter. |
| JMP script | [`open_in_jmp.jsl`](open_in_jmp.jsl) | Opens the Gage R&R and factorial tables in JMP to plot the variability chart, capability distribution, and least-squares model. |
| Laboratory SOP | [`docs/SOP-MET-001.md`](docs/SOP-MET-001.md) | Sets out pre-session checks, channel rejection rules, registration checks, height caveats, and periodic repeatability reviews. |

Gage R&R, the factorial experiment, the JMP script, the laboratory SOP, and bow and warp are an extra metrology layer. They are not official hackathon score items.

## Measured results on the real files

### Quality control gate

Coral-QD reads 111 channels from four different vendor JSON sidecar layouts (plus derived products) into one `CalibratedChannel` schema without rescaling stored `float32` values. Out of 111 channels, 66 pass, 32 have warnings, 10 are quarantined, and 3 fail.

All 10 quarantined channels are Polymer FIRE stiffness, adhesion, and error maps from the fine and broad polymer scenes. Deflection sensitivity is stored as `Calibrated: false` in `package_qc.json` and again in `experiment_metadata.json`, so those maps cannot be converted to MPa or nN. The 4 Polymer FIRE topography channels pass because topography comes from the Z scanner rather than cantilever deflection.

Three channels fail completely: Brass `composition_raw` and `height_shape_from_shading_raw` are 100% NaN, and the wire supplement survey image `r00_sem_se` is 51.0% NaN with 88 empty scan lines. Among the warnings, the wire AFM file labelled `60 um` is the same scan as the `20 um` file (`NCC = 0.977`), and matching candidate widths against the `60 um` Nb EDS map supports `20 um` (`NCC = 0.77` at `20 um` versus `0.15` at `60 um`). The `700 um` wire overview covers `700 x 674 um` on a square pixel grid, giving 3.65% pixel aspect anisotropy (`0.7007 um/px` in X versus `0.6751 um/px` in Y). In the 15 Dec supplement, the eight `200 um` EDS frames were saved with `actual_num_lines = 10` of `400`, so they are warned as partial snapshots.

### Cross-modal registration

On brass, aligning AFM trace height onto the SEM/BSD frame gives a stage correction of `+10.84 um` in X and `-6.28 um` in Y with a combined uncertainty of `279 nm`. Normalized cross-correlation rises from `-0.18` at the saved stage coordinates to `0.91` after image alignment. An independent centroid of the dark inclusion agrees within `1.52 um`, and an SE-only registration cross-check agrees within `73 nm` (smaller than the `440 nm` combined uncertainty). The vendor's own feature-aligned AFM product still differs from the BSD height map by `2.57 um`.

On wire, the three-way alignment loop across `20 um` AFM, `60 um` Nb EDS, and `60 um` SE has a closure error of `173 nm`, which is smaller than its combined uncertainty of `282 nm`. On polymer, the `22 um` AFM aligns onto the `40 um` SEM/BSD frame (`+2.73 um` in X, `-3.98 um` in Y, uncertainty `120 nm`, `NCC = 0.56`). The `15 kV` polymer SE frame does not correlate with the `7.5 kV` SE frame (`NCC = 0.05`, below the `0.2` cutoff), so it stays unregistered (`not_registrable`) instead of getting a forced shift.

### Height reconstruction and surface metrology

Height reconstructions are tested on four non-overlapping spatial-block folds (left versus right and top versus bottom), with AFM trace used as a comparative reference rather than a certified height standard. On those blocks, the vendor BSD shape-from-shading height matches AFM with a mean hold-out RMSE of `14.6 nm` on brass (`r = 0.80`; `20.0 nm` uncalibrated) and `10.0 nm` on polymer (`9.6 nm` raw, `r = 0.50`). On the same brass blocks, AFM trace compared against AFM retrace gives a mean RMSE of `8.8 nm` (`r = 0.86`), which sets the baseline repeatability between two AFM scans of the same area.

Our two-parameter Frankot-Chellappa BSD model is still the weak model and does not match AFM well enough to replace AFM or the vendor height map. Its mean hold-out RMSE is `31.3 nm` on brass (`r = 0.10`, median per-pixel uncertainty `sigma_z = 25 nm`, close to a flat surface at `32.5 nm`) and `11.1 nm` on polymer (`r = 0.35`, median `sigma_z = 12 nm`, close to a flat surface at `11.4 nm`). On brass, it tracks AFM on the left and right folds containing the inclusion (`r = 0.76` and `0.66`), but gives negative correlations on the nearly flat top and bottom folds (`r = -0.28` and `-0.76`). It stays in the outputs with its `not reliable` verdict and per-pixel uncertainty, and it is not tuned further.

Comparative SEMI MF534 bow, SEMI MF1390 warp, curvature radii (`Rx`, `Ry`), and ISO 25178 areal roughness (`Sa`, `Sq`, `Sz`) are computed on every height map in `outputs/surface/surface_metrology.csv`. Every roughness row is reported with its field size and the `5 um` Gaussian L-filter cutoff.

### Material classification and next-scan plan

On brass, net counts from the Cu and Zn K lines support two phases with `Cu/(Cu+Zn)` net-count ratios of `0.72` (consistent with alpha brass) and `0.65` (consistent with beta-prime brass), plus a small low-count inclusion (`23.1 um^2`, 1.4% of pixels) that holds too few counts to name chemically. Those numbers are relative net-count ratios, not calibrated weight percentages.

On polymer, EDS remains a silicon substrate signal: 96.3% of the field is silicon-dominated because PS and LDPE are both hydrocarbons on a silicon wafer, and the silicon EDS signal does not correlate with the BSD polymer domains (`r = -0.08`). Those polymer domains are therefore attributed to topographic and BSD contrast, not chemical EDS contrast.

On the Nb3Sn wire, stored element maps support Nb3Sn filaments, a copper matrix, and a Ta diffusion barrier. The Ta line overlaps the Si K line at `1.74 keV`, and the class name states that overlap explicitly. Even though wire has no four-quadrant BSD, the planner runs on SE, EDS, and AFM and ranks `20 x 20 um` scan tiles across every scene in `outputs/planner/next_rois.csv`.

### Repeatability, Gage R&R, and factorial experiment

Across full `500 x 500` pixel AFM frames, brass trace versus retrace gives an RMSE of `12.01 nm` and a median absolute difference of `5.22 nm`, while polymer trace versus retrace gives an RMSE of `15.43 nm` and a median absolute difference of `3.98 nm`. Crossed Gage R&R on brass block roughness (`Sq` across 16 blocks and 4 height methods: AFM trace, AFM retrace, vendor shape-from-shading, and Coral-QD BSD) gives `%GRR = 34.9%` and `NDC = 3.78`. A `%GRR` near `35%` means the four methods do not agree closely and cannot be treated as interchangeable.

The `2^3` factorial experiment tests registration mode, integrator damping, and quadrant subset on brass hold-out RMSE, giving a mean RMSE of `26.6 nm` and `Cpk = 0.515` against a `50 nm` upper comparison limit. That `50 nm` limit is a reporting choice for this project, not a certified product tolerance. All statistical tables are saved in `outputs/stats/`, and `open_in_jmp.jsl` opens them directly in JMP.

## Where this repository differs from earlier planning notes

Where earlier planning notes disagree with the official Challenge 1.22 text or the real archives, the official challenge text and the actual files take priority.

- The six evaluation items listed in the challenge section above are the official scoring criteria. Gage R&R, the factorial experiment, the JMP script, the SOP, and bow and warp are an extra metrology layer.
- The submission form has no `"Cross-corelative"` tag. The tags that exist and fit are `SEM/TEM/STEM`, `SPM/AFM`, `Student team`, and `Valency MCP` if it was used.
- Only the public repository link is required for submission, while the video and two-page write-up are optional. A video script is in `docs/video-script.md`, and the two-page PDF is in `report/Coral-QD.pdf`.
- The `200 um` and `440 um` wire fields exist only in the 15 Dec `Wire_EDS_Supplement` archive. The original wire archive contains only the `700 um`, `60 um`, and `20 um` fields.
- The starter notebook in each of the three main archives points `DATA` to `data/Hackathon`, a folder that does not exist inside those archives. Also, `package_qc.json` claims `SHA256SUMS.txt` covers every file, but only the 15 Dec supplement includes one.
- The "Detailed description" link in the central challenge README points to a `1.23` folder for a different problem. This repository follows the official `1.22` folder.

## Transfer to optical packaging metrology

This dataset contains SEM, four-quadrant BSD, EDS, and AFM images, including a polymer film on silicon. It is not a `1550 nm` optical measurement, and this repository does not invent optical coupling-loss numbers.

The same software steps apply to a brightfield microscope or white-light interferometry inspection station without changing their design: loading TIFF images and JSON sidecars into one checked schema, stopping files that lack valid micrometre-per-pixel calibration, aligning a wide camera to a slow height sensor with residual uncertainty reported in nanometres, reporting bow and warp next to the field size, and keeping a Gage R&R, JMP, and SOP record. A surface sag measured this way can be used as an input to an optical edge-coupling budget, although the coupling budget itself is not calculated here.

## Data provenance, prior work, and license

The four Quantum Design archives are an internal review draft rather than a public release, so the microscopy files are not committed to this repository. Running `scripts/download_data.py` downloads the archives and checks `data/checksums/archives.sha256`, while `data/checksums/files.sha256` checks individual files after unpacking.

To meet the hackathon integrity requirement for disclosing prior work, two earlier repositories by the same author are listed here. The ordered QC rule list and the marimo workbench follow the same layout idea used in [phaselenser](https://github.com/rishimadhuvairy/phaselenser), although no code is copied from that repository. [msne-402-impact-lab](https://github.com/rishimadhuvairy/msne-402-impact-lab) is earlier lab work by the same author and is not used here.

This codebase is released under the MIT License. The Quantum Design microscopy files are not covered by this license.
