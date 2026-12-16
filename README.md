# Coral-QD

**Calibrated Python 2D/3D Surface Metrology, Sub-Pixel Cross-Modal Alignment, Gage R&R / DoE, JMP `.jsl` Export & Lab SOP Pipeline — Built on Real Multi-Modal Microscopy Data (ML for Microscopy Hackathon 3, Challenge 1.22).**

Coral-QD reads the Quantum Design FusionScope exports for two-phase brass, phase-separated PS/LDPE on silicon, and Nb3Sn wire, and turns them into a QC gate, a registration with an uncertainty, a height comparison against AFM, an EDS material call, and a ranked 20 x 20 um next scan.

Heights in this dataset are comparative, not certified standards. Saved stage coordinates help place a scan and do not certify the registration. Both limits are the package authors' own, and the numbers below are reported that way.

## Run it

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/download_data.py
.venv/bin/python scripts/run_workbench.py
```

The last command rebuilds the tables if they are missing, then opens the workbench at <http://127.0.0.1:8765>. Five tabs: QC, registration, height, next scan, stats. Add `--rebuild` to recompute. `python -m pytest` runs the tests against the real files.

## What the official challenge asks for

The challenge scores feature detection and segmentation, EDS-supported material classification, agreement of predicted surface geometry with AFM, cross-modal reasoning, efficient measurement plans, and uncertainty. Coral-QD does those four tasks on all three samples:

| Task | Where | What came out |
| --- | --- | --- |
| Explain the contrast | `src/correlative_planner.py` | Each feature is chemical, topographic, mechanical, or mixed, with the channels named. Polymer domains are topographic: EDS is silicon and does not follow them. |
| Predict the surface | `src/photometric_stereo.py` | Four BSD quadrants, Frankot-Chellappa integration, two fitted numbers, checked on spatial blocks against AFM and against the vendor shape-from-shading height. |
| Find features and recommend a scan | `src/eds_classifier.py`, `src/correlative_planner.py` | Ranked features and ranked 20 x 20 um tiles. The query box reads a request such as "Cu-rich high relief" with no language model. |
| Transfer across samples | the same code | Brass, polymer, and wire, including the wire path that has no four-quadrant BSD. |

## Engineering deliverables

| | |
| --- | --- |
| QC gate | [`src/qc_checker.py`](src/qc_checker.py) |
| Registration | [`src/register.py`](src/register.py) |
| Height, bow, roughness | [`src/surface_metrology.py`](src/surface_metrology.py) |
| JMP script | [`open_in_jmp.jsl`](open_in_jmp.jsl) |
| Lab SOP | [`docs/SOP-MET-001.md`](docs/SOP-MET-001.md) |

Gage R&R, the factorial, the JMP script, the SOP, and bow/warp are an extra metrology layer. They are not official score items.

## Results on the real files

**QC.** 111 channels, four sidecar layouts, one `CalibratedChannel`. Polymer FIRE stiffness, adhesion and error are quarantined: the deflection sensitivity is stored `Calibrated: false` in `package_qc.json` and again in the experiment metadata. FIRE topography is kept, because it comes from the Z scanner. Brass `composition_raw` and `height_shape_from_shading_raw` are entirely NaN. The wire AFM file labelled 60 um is the same scan as the 20 um file (correlation 0.98); image evidence supports 20 um. The 700 um overview is 700 x 674 um on a square grid, so the pixels are 3.65% rectangular. The 15 Dec supplement's 200 um EDS frames were saved with 10 of 400 lines marked complete.

**Registration.** Brass AFM onto the SEM frame: stage correction about **+10.8 um in x and -6.3 um in y**, uncertainty about 280 nm. The correlation is 0.91, against -0.18 at the stage prior. A centroid of the dark inclusion, measured separately, agrees within 1.5 um. The vendor's own feature-aligned AFM product is still about 2.6 um off the BSD height. The wire AFM / EDS / SE loop closes inside its combined uncertainty. The 15 kV polymer SE frame does not correlate with the 7.5 kV frame and is reported as not registrable instead of being given a forced shift.

**Height.** On spatial blocks, vendor shape-from-shading matches AFM with mean RMSE about 15 nm on brass (correlation 0.80) and about 10 nm on polymer (correlation 0.50). AFM trace against retrace on those same blocks is about 9 nm on brass, which is the repeatability floor. The two-parameter BSD reconstruction does not beat the vendor and is not reliable as a height on these samples: on brass it tracks the AFM only in the half of the field that has the inclusion. It ships anyway, with that verdict and a per-pixel uncertainty, and it is not tuned further.

**Materials.** Brass Cu and Zn K lines support two phases, net-count ratio Cu/(Cu+Zn) about 0.72 and 0.65, plus a small low-count inclusion. That ratio is not a weight percent. Wire maps support Nb3Sn filaments, a copper matrix and a Ta barrier. The Ta line overlaps Si K at 1.74 keV, and the class name says so.

**Repeatability.** Brass AFM trace against retrace: RMSE 12 nm, median absolute difference 5 nm. Crossed Gage R&R on brass block roughness, four methods: about 35% GRR and NDC about 4. A %GRR at that level means the methods do not agree tightly. The factorial and `open_in_jmp.jsl` are in `outputs/stats` and the repo root. The 50 nm line used for Cpk is a comparison limit chosen for this report, not a certified tolerance.

## Where this differs from the planning notes

The official challenge text wins where the two disagree.

- The evaluation criteria above are the official ones. Gage R&R, the factorial, JMP, the SOP and bow/warp are extra.
- There is no "Cross-corelative" tag on the submission form. The tags that exist and fit are SEM/TEM/STEM, SPM/AFM, Student team, and Valency MCP if it was used.
- Only the repository link is required. The video and the write-up are optional. A script is in `docs/video-script.md`. The two-page PDF is `report/Coral-QD.pdf`.
- The 200 um and 440 um wire fields exist only in the 15 Dec `Wire_EDS_Supplement`. The original wire package is 700, 60 and 20 um.
- The starter notebook in every archive points `DATA` at `data/Hackathon`, which is not a folder in the archive. `package_qc.json` says `SHA256SUMS.txt` covers every file; only the supplement ships one.
- The "Detailed description" link in the challenge README points at a 1.23 folder that is a different challenge. The text used here is the 1.22 folder.

## Transfer to optical packaging metrology

This dataset is SEM, four-quadrant BSD, EDS and AFM, including a polymer on silicon. It is not a 1550 nm measurement, and this repo does not invent one. The same pieces move to a brightfield or white-light inspection station without changing their job: a TIFF plus a JSON sidecar checked into one schema, a micrometre-per-pixel calibration that fails closed, a sub-pixel alignment between a wide camera and a slow height sensor with the residual in nanometres, a bow and warp number with the field size written next to it, and a Gage / JMP / SOP trail for the station. A sag measured that way is the input to a coupling budget. The budget itself is not computed here.

## Data and prior work

The four archives are an internal review draft, not a public release, so the microscopy files are not in this repository. `scripts/download_data.py` fetches them and checks `data/checksums/archives.sha256`. `data/checksums/files.sha256` is the per-file manifest this repo verifies.

The QC rules are written as an ordered list, which is the same idea as the checker in [phaselenser](https://github.com/rishimadhuvairy/phaselenser), and the workbench is a marimo app in the same style. No code is copied from that repo. [msne-402-impact-lab](https://github.com/rishimadhuvairy/msne-402-impact-lab) is earlier lab work by the same author and is not used here. Both are named because the hackathon integrity agreement asks for pre-hackathon work to be disclosed.

## License

MIT. The Quantum Design data are not covered by this license.
