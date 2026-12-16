# Coral-QD

Calibrated correlative SEM / 4-quadrant BSD / EDS / AFM metrology on real Quantum Design FusionScope data
(ML for Microscopy Hackathon 3, challenge 1.22 "Find It, Measure It: AI-Guided Correlative Microscopy").

Work in progress on branch `pipeline`. This README is completed as each pipeline step lands.

## Data

The data are the organizers' Quantum Design FusionScope package (four archives, about 846 MB). The package is
marked "internal review draft, not a public release", so no microscopy files are committed here. Download and
unpack them with:

```bash
python scripts/download_data.py
```

The script checks each archive against `data/checksums/archives.sha256` and unpacks it under `data/raw/`
(gitignored). `data/checksums/files.sha256` holds the SHA-256 of every TIFF and JSON sidecar, and the test
suite verifies the unpacked files against it.

## Step 1: ingest and QC gate

```bash
python -m src.qc_checker --csv outputs/qc/qc_channels.csv
pytest
```

- `src/ingest.py` reads all 111 TIFF channels of the four archives into one `CalibratedChannel` schema, across
  four different sidecar layouts (Brass `frame_info`, Polymer `source_frame_info`, Wire `scan_width_um`, and the
  Dec 15 Wire EDS supplement `region`/`frame`). Values are never rescaled; heights stay in micrometres.
- `src/qc_checker.py` applies ordered, deterministic rules (shape, dtype, calibration, NaN, stored range,
  clipping, partial frames, scan-line streaks, focus sharpness, calibration flags) and gives every channel one
  status: PASS, WARN, QUARANTINE or FAIL.

What the gate found in the real package (`outputs/qc/`):

- Polymer FIRE stiffness, adhesion and error maps are quarantined. Two independent metadata sources agree that
  the cantilever deflection sensitivity was stored as `Calibrated: false` (`package_qc.json` and
  `experiment_metadata.json`). FIRE topography comes from the Z scanner and is kept.
- Brass `composition_raw` and `height_shape_from_shading_raw` are entirely NaN; only the `_processed` layers are usable.
- `package_qc.json` says `SHA256SUMS.txt` covers every file, but only the Wire EDS supplement ships one
  (65 entries, all verified). The other three archives have none.
- All three starter notebooks set `DATA = data/Hackathon`, a folder that does not exist in any archive.
- The Wire 700 µm overview is 700 × 674.4 µm on a 1000 × 1000 grid: 3.65 % pixel-aspect anisotropy.
- The supplement's 200 µm EDS maps were saved with `actual_num_lines = 10` of 400 (a partially updated frame).
- The Brass AFM pixel is 0.28 % taller than wide (0.04826 vs 0.04812 µm/px), matching the vendor's
  SEM/AFM scale ratios 1.7250 / 1.7299 exactly.

## License

MIT. The Quantum Design data are not covered by this license and are not redistributed here.
