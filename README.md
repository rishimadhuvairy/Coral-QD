# Coral-QD

Coral-QD is a calibrated Python microscopy pipeline and browser workbench. It processes Quantum Design FusionScope data from three real samples: two-phase brass, phase-separated PS/LDPE polymer on silicon, and Nb3Sn superconducting wire.

## The problem

A Quantum Design FusionScope holds two microscopes in one chamber. The scanning electron microscope (SEM) is fast and images a wide area, using four directional backscatter detectors (4Q-BSD) and energy-dispersive X-ray spectroscopy (EDS) chemical maps. The atomic force microscope (AFM) measures nanoscale surface height, but it is slow and covers a smaller area.

Working with these exports creates three practical problems for an operator:

1. **Pictures do not line up.** Images from SEM, BSD, EDS, and AFM come from different sensors and stage moves, so their saved stage coordinates do not line up pixel for pixel.
2. **Bad files must be stopped.** The raw archives use four different JSON metadata layouts and contain empty NaN images, unfinished frames, duplicate scans with conflicting widths, and uncalibrated channels that must be blocked before anyone calculates numbers from them.
3. **Slow scans need a plan.** Because an AFM scan takes much longer than an SEM image, the operator needs a ranked list of `20 x 20 um` regions showing where to spend the slow scan.

Coral-QD addresses those problems in four steps: checking every file first, aligning the images with a stated uncertainty in nanometres, testing BSD height reconstructions against AFM, and producing a ranked list of features and `20 x 20 um` tiles.

Two dataset limits apply to every number in this repository. Heights in these files are comparative measurements. Saved stage coordinates are the starting positions, and the reported registration is the measured image shift with its uncertainty. Both limits come from the dataset authors, and all results below follow them.

## How to run it

Run these commands from the repository root to set up Python and start the workbench. The SEM, AFM, EDS, and comparative height frames are already in `data/workbench`.

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/run_workbench.py
```

The last command builds any missing CSV tables and opens the marimo workbench in a browser at <http://127.0.0.1:8765>. Pull the latest `main` branch before you start. Stop any older `run_workbench.py` process already running on port 8765. Then run `python scripts/run_workbench.py`. That sequence opens the current one-sample workbench at <http://127.0.0.1:8765>. Add `--rebuild` to recompute every table. That recompute needs the full archives: run `.venv/bin/python scripts/download_data.py` first (about 846 MB). Run `python -m pytest` to run the test suite. The workbench picture tests use `data/workbench`. The full pipeline tests use the downloaded archives.

## What the workbench shows

The workbench in `app.py` shows one sample at a time. A dropdown selects Brass, Polymer, or Wire.

The page shows four pictures for that sample: the SEM frame, the AFM height, the annular BSD height, and one EDS map. Those pictures are the committed frames in `data/workbench`. The registration shift, the height error, and the uncertainty are written beside the pictures. Heights are labelled as comparative measurements. Wire has no four-quadrant BSD. Its page shows the SEM frame, the AFM height, and the EDS map.

The hold-out RMSE chart (`outputs/figures/height_rmse.png`) sits under the pictures, next to the height comparison. Under that, short tables list the QC failures for that sample, the unregistered `15 kV` polymer SE frame (`polymer_se15kv_to_se7p5kv`, NCC below `0.20`), and the top ranked `20 x 20 um` tiles from `outputs/planner/next_rois.csv`. Those tiles recommend where a slower, higher-resolution AFM measurement is most useful, moving from a broad survey to a targeted scan. The QC status chart (`outputs/figures/qc_status.png`) sits with those failure rows. Ranked features from `outputs/planner/features.csv` stay on the page, with the channel list for each conclusion. Comparative AFM bow, warp, and roughness for the sample are in a short table, followed by the brass roughness-by-method chart (`outputs/figures/gage_methods.png`). A recorded-numbers line keeps the channel counts, brass Gage `%GRR` and `NDC`, trace-versus-retrace RMSE, and the factorial `Cpk`. `open_in_jmp.jsl` still opens those tables in JMP.

The slots read `data/workbench` directly. Brass and polymer show the SEM frame, the AFM height, the comparative annular height array, and one EDS map. Wire shows the 60 um SEM frame, the nested 20 um AFM height, and the Nb EDS map.

## What the final output is worth

Running Coral-QD gives an operator checked CSV tables, calibrated plots, a two-page PDF summary (`report/Coral-QD.pdf`), a JMP script (`open_in_jmp.jsl`), and a laboratory SOP (`docs/SOP-MET-001.md`). Together, those outputs stop empty and uncalibrated files from entering calculations, replace raw stage coordinates with measured image shifts and nanometre uncertainty estimates, test whether fast BSD shading is accurate enough to replace AFM, record which channels support each feature, rank those features, and rank where the next slow `20 x 20 um` AFM scan will add the most new information.

The outputs are also clear about what they cannot certify. They do not turn comparative AFM or BSD heights into certified standards, they do not certify pixel registration, they do not turn relative EDS counts into calibrated weight percentages, they do not read calibrated modulus or force from quarantined FIRE maps, and they do not treat the `50 nm` reporting limit for `Cpk` as a certified product tolerance.

## What the workflow reports

The workflow detects and ranks features, names the channels that support each conclusion, compares BSD height with AFM, recommends where a slower or higher-resolution measurement is most useful, and reports uncertainty. The same code runs on brass, polymer, and wire.

| Workflow output | Module | Outcome |
| --- | --- | --- |
| Explain the image contrast | `src/correlative_planner.py` | Each feature is labelled as chemical, topographic, uncalibrated mechanical, mixed, or no single dominant contrast. The channel list on that row is the evidence for that conclusion. A polymer bright-BSD domain is topographic and outside the AFM scan. Its channel list names BSD contrast and states that Si EDS does not follow the domain (`r = -0.08`). |
| Predict surface height from BSD | `src/photometric_stereo.py` | Four BSD quadrants are integrated into a comparative height map using the annular detector geometry, then tested on non-overlapping spatial blocks with the plane removed against AFM and against the vendor shape-from-shading height. |
| Find features and rank the next scan | `src/eds_classifier.py`, `src/correlative_planner.py` | The pipeline outputs 46 ranked features and ranked `20 x 20 um` tiles across all scenes. Rank is inside each scene. The query box filters requests such as `"Cu-rich high relief"` with deterministic rules and no language model. |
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

Gage R&R, the factorial experiment, the JMP script, the laboratory SOP, and bow and warp are an extra metrology layer.

## Measured results on the real files

### Quality control gate

Coral-QD reads 111 channels from four different vendor JSON sidecar layouts (plus derived products) into one `CalibratedChannel` schema without rescaling stored `float32` values. Out of 111 channels, 66 pass, 32 have warnings, 10 are quarantined, and 3 fail.

All 10 quarantined channels are Polymer FIRE stiffness, adhesion, and error maps from the fine and broad polymer scenes. Deflection sensitivity is stored as `Calibrated: false` in `package_qc.json` and again in `experiment_metadata.json`, so those maps cannot be converted to MPa or nN. The 4 Polymer FIRE topography channels pass because topography comes directly from the Z scanner.

Three channels fail completely: Brass `composition_raw` and `height_shape_from_shading_raw` are 100% NaN, and the wire supplement survey image `r00_sem_se` is 51.0% NaN with 88 empty scan lines. Among the warnings, the wire AFM file labelled `60 um` is the same scan as the `20 um` file (`NCC = 0.977`), and matching candidate widths against the `60 um` Nb EDS map supports `20 um` (`NCC = 0.77` at `20 um` versus `0.15` at `60 um`). The `700 um` wire overview covers `700 x 674 um` on a square pixel grid, giving 3.65% pixel aspect anisotropy (`0.7007 um/px` in X versus `0.6751 um/px` in Y). In the 15 Dec supplement, the eight `200 um` EDS frames were saved with `actual_num_lines = 10` of `400`, so they are warned as partial snapshots.

### Cross-modal registration

On brass, aligning AFM trace height onto the SEM/BSD frame (`brass_afm_trace_to_sem`) gives a stage correction of `+10.84 um` in X and `-6.28 um` in Y with a combined uncertainty of `387 nm`. Normalized cross-correlation rises from `-0.18` at the saved stage coordinates to `0.91` after image alignment. An independent centroid of the dark inclusion agrees within `1.52 um`, and an SE-only registration cross-check agrees within `73 nm` (smaller than the `570 nm` combined uncertainty). The vendor feature-aligned AFM check (`brass_vendor_aligned_afm_check`) has a stage correction of `+2.43 um` in X and `-0.84 um` in Y. The offset magnitude is `2.57 um`.

On wire, the three-way alignment loop across `20 um` AFM, `60 um` Nb EDS, and `60 um` SE has a closure error of `173 nm`, which is smaller than its combined uncertainty of `276 nm`. On polymer, the `22 um` AFM aligns onto the `40 um` SEM/BSD frame (`polymer_afm_to_sem`: `+2.73 um` in X, `-3.98 um` in Y, uncertainty `172 nm`, `NCC = 0.56`). The `15 kV` polymer SE frame does not correlate with the `7.5 kV` SE frame (`NCC = 0.05`, below the `0.20` cutoff), so it stays unregistered (`not_registrable`). No shift is applied.

### Height reconstruction and surface metrology

Height reconstructions are tested on four non-overlapping spatial-block folds (left versus right and top versus bottom) with the plane removed on each block. AFM trace is the comparative reference. On brass, Coral-QD's comparative BSD height map reaches a mean hold-out RMSE of `13.4 nm` and a correlation of `0.82` with median per-pixel uncertainty `sigma_z = 15 nm`, compared with `14.6 nm` and correlation `0.80` for the vendor gain-calibrated shape-from-shading map. On the same brass blocks, AFM trace compared against AFM retrace gives a mean RMSE of `8.8 nm` (`r = 0.86`), which remains the tighter baseline repeatability between two AFM scans of the same area.

On polymer, Coral-QD's comparative BSD height map reaches a mean hold-out RMSE of `10.0 nm` and a correlation of `0.50` with median per-pixel uncertainty `sigma_z = 10 nm`, matching the vendor gain-calibrated shape-from-shading map (`10.0 nm` RMSE and correlation `0.50`). The stored-scale raw vendor map on the same blocks is `9.6 nm` RMSE and correlation `0.50`. Based on these spatial-block results, the verdict table marks the brass BSD map usable for relative relief and marks the polymer BSD map `partial: large features only; use AFM for fine roughness`. All reconstructed heights are comparative measurements.

Comparative SEMI MF534 bow, SEMI MF1390 warp, curvature radii (`Rx`, `Ry`), and ISO 25178 areal roughness (`Sa`, `Sq`, `Sz`) are computed on every height map in `outputs/surface/surface_metrology.csv`. Every roughness row is reported with its field size and the `5 um` Gaussian L-filter cutoff.

### Material classification and next-scan plan

On brass, net counts from the Cu and Zn K lines support two phases with `Cu/(Cu+Zn)` net-count ratios of `0.72` (consistent with alpha brass) and `0.65` (consistent with beta-prime brass), plus a small low-count inclusion class (`23.1 um^2`, 1.4% of pixels) that holds too few counts to name chemically. The feature table lists that class on the survey grid at `21.5 um^2`. The lowest 2% of Cu+Zn counts covers `32.0 um^2` and is a wider low-count mask. Those numbers are relative net-count ratios.

On polymer, EDS remains a silicon substrate signal: 96.3% of the field is the thin film over Si substrate (Si enriched), because PS and LDPE are both hydrocarbons on a silicon wafer. The silicon correlation with the BSD polymer domains is `r = -0.08`. Those polymer domains are topographic BSD contrast. The silicon EDS signal stays a substrate measurement.

On the Nb3Sn wire, stored element maps support Nb3Sn filaments, a copper matrix, and a Ta diffusion barrier. The Ta line overlaps the Si K line at `1.74 keV`, and the class name states that overlap explicitly. Even though wire has no four-quadrant BSD, the planner runs on SE, EDS, and AFM and ranks `20 x 20 um` scan tiles across every scene in `outputs/planner/next_rois.csv`.

### Repeatability, Gage R&R, and factorial experiment

Across full `500 x 500` pixel AFM frames, brass trace versus retrace gives an RMSE of `12.01 nm` and a median absolute difference of `5.22 nm`, while polymer trace versus retrace gives an RMSE of `15.43 nm` and a median absolute difference of `3.98 nm`. Crossed Gage R&R on brass block roughness (`Sq` across 16 blocks and 4 height methods: AFM trace, AFM retrace, vendor shape-from-shading, and Coral-QD BSD) gives `%GRR = 25.5%` and `NDC = 5.35`. A `%GRR` in the `10%` to `30%` range shows moderate disagreement across the four methods, so they should not be treated as interchangeable.

The `2^3` factorial experiment tests registration mode, integrator damping, and quadrant subset on brass hold-out RMSE, giving a mean RMSE of `26.6 nm` and `Cpk = 0.515` against a `50 nm` upper comparison limit. That `50 nm` limit is a reporting choice for this project. All statistical tables are saved in `outputs/stats/`, and `open_in_jmp.jsl` opens them directly in JMP.

## Where this repository differs from earlier planning notes

Where earlier planning notes disagree with the official Challenge 1.22 text or the real archives, the official challenge text and the actual files take priority.

- Gage R&R, the factorial experiment, the JMP script, the SOP, and bow and warp are an extra metrology layer. A video script is in `docs/video-script.md`, and the two-page PDF is in `report/Coral-QD.pdf`.
- The `200 um` and `440 um` wire fields exist only in the 15 Dec `Wire_EDS_Supplement` archive. The original wire archive contains only the `700 um`, `60 um`, and `20 um` fields.
- The starter notebook in each of the three main archives points `DATA` to `data/Hackathon`, a folder that does not exist inside those archives. Also, `package_qc.json` claims `SHA256SUMS.txt` covers every file, but only the 15 Dec supplement includes one.
- The "Detailed description" link in the central challenge README points to a `1.23` folder for a different problem. This repository follows the official `1.22` folder.

## Data provenance, prior work, and license

The SEM, AFM, and EDS frames shown in the workbench are copies of the Quantum Design records for those channels, stored in `data/workbench`. The brass and polymer height files in that folder are the annular BSD integrals in micrometres. They are comparative height measurements. `scripts/download_data.py` fetches the full four archives into `data/raw` when a complete recompute is needed, and checks `data/checksums/archives.sha256`. `data/checksums/files.sha256` checks individual files after unpacking.

The ordered QC rule list and the marimo workbench follow the same layout idea used in [phaselenser](https://github.com/rishimadhuvairy/phaselenser), although no code is copied from that repository.

This codebase is released under the MIT License. The Quantum Design microscopy files are not covered by this license.
