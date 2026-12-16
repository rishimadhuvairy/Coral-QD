"""Deterministic metadata and image QC gate for the FusionScope exports.

Every channel gets one status, decided by rules applied in this order:

1. The sidecar parses into a known schema and declares the same shape as the TIFF.
2. The TIFF stores float32 values (no rescaling to 8/16-bit).
3. Physical calibration exists: um_per_px in X and Y is finite and positive.
   Pixel-aspect anisotropy above 1 % is a warning; it is reported in %.
4. NaN pixels: any NaN in a primary channel is a warning, more than 50 % fails.
   Products resampled onto another grid are allowed NaN outside their field.
5. Stored min/max in the sidecar must match the array within 0.1 % of range.
6. Clipping: more than 2 % of pixels pinned at the array minimum or maximum warns.
   EDS maps are exempt (zero counts are real data), masks are exempt.
7. Partial frames: actual_num_lines below num_lines warns (frame was still updating).
8. Scan-line streak index and Tenengrad focus sharpness are measured and reported.
9. Calibration flags: any channel derived from cantilever deflection when the stored
   deflection sensitivity says ``Calibrated: false`` is QUARANTINED. That covers
   Polymer FIRE stiffness, adhesion and error maps. FIRE topography is read from the
   Z scanner, not from deflection, so it is kept.
10. Duplicate scans: two height exports of one sample holding the same scan under
    different scan widths are flagged (the Wire "60 um" AFM file is the 20 um scan).

Status precedence: FAIL > QUARANTINE > WARN > PASS. A quarantined channel stays
viewable as relative contrast but is excluded from every quantitative number.

Package checks run separately: SHA-256 manifests, starter-notebook data paths and the
two independent sources of the Polymer ``calibrated=false`` flag.

    python -m src.qc_checker                      # print the QC table
    python -m src.qc_checker --write-checksums    # regenerate data/checksums/files.sha256
"""

from __future__ import annotations

import argparse
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage

from src import ingest
from src.ingest import CalibratedChannel

REPO = ingest.REPO
FILE_CHECKSUMS = REPO / "data" / "checksums" / "files.sha256"

ANISOTROPY_WARN = 0.01
NAN_FAIL = 0.50
STORED_RANGE_TOL = 1e-3
CLIP_WARN = 0.02
STREAK_WARN = 0.35

DEFLECTION_DERIVED = ("FIRE_STIFFNESS", "FIRE_ADHESION", "FIRE_ERROR")
STATUS_ORDER = {"PASS": 0, "WARN": 1, "QUARANTINE": 2, "FAIL": 3}


@dataclass
class ChannelQC:
    channel_id: str
    sample: str
    scene: str
    modality: str
    status: str = "PASS"
    reasons: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    schema: str = ""
    shape_ok: bool = True
    dtype: str = ""
    um_per_px_x: float | None = None
    um_per_px_y: float | None = None
    aspect_anisotropy_pct: float | None = None
    nan_pct: float = 0.0
    clip_low_pct: float = 0.0
    clip_high_pct: float = 0.0
    streak_index: float | None = None
    tenengrad: float | None = None
    stored_range_ok: bool | None = None
    partial_frame: bool = False
    quantitative: bool = True
    interpretation: str = ""

    def escalate(self, status: str, reason: str) -> None:
        if STATUS_ORDER[status] > STATUS_ORDER[self.status]:
            self.status = status
        self.reasons.append(reason)


@dataclass
class PackageFinding:
    package: str
    check: str
    status: str
    detail: str


# --------------------------------------------------------------------------
# Image measures

def robust_scale(arr: np.ndarray) -> float:
    finite = arr[np.isfinite(arr)]
    if finite.size == 0:
        return 0.0
    lo, hi = np.percentile(finite, [1, 99])
    return float(hi - lo)


def tenengrad(arr: np.ndarray) -> float:
    """Mean squared Sobel gradient of the image scaled to its 1-99 % range."""
    scale = robust_scale(arr)
    if scale <= 0:
        return 0.0
    img = np.nan_to_num((arr - np.nanmedian(arr)) / scale)
    gx = ndimage.sobel(img, axis=1)
    gy = ndimage.sobel(img, axis=0)
    return float(np.mean(gx * gx + gy * gy))


def streak_index(arr: np.ndarray) -> float:
    """Median jump between consecutive scan-line medians over the image's robust spread.

    Near 0 for clean images; large values mean line-to-line offsets dominate,
    which is the classic AFM scan-line artifact.
    """
    scale = robust_scale(arr)
    if scale <= 0 or arr.shape[0] < 3:
        return 0.0
    keep = np.isfinite(arr).any(axis=1)
    rows = np.nanmedian(arr[keep], axis=1)
    if rows.size < 3:
        return 0.0
    within = np.nanmedian(np.abs(np.diff(arr[keep], axis=1)))
    jumps = np.abs(np.diff(rows))
    return float(np.median(jumps) / max(within, 1e-12) / 10.0)


# --------------------------------------------------------------------------
# Package-level checks

def _read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def deflection_calibration_flags(root: Path | None = None) -> dict[str, bool | None]:
    """Return the Polymer calibrated flag from both independent sources."""
    root = Path(root or ingest.data_root())
    poly = ingest.package_dir("FusionScope_Hackathon_Polymer_Dataset_20261202", root)
    out: dict[str, bool | None] = {"package_qc": None, "experiment_metadata": None}
    qc_path = poly / "metadata" / "package_qc.json"
    if qc_path.exists():
        text = str(_read_json(qc_path).get("polymer_fire_calibration", ""))
        if "calibrated=false" in text.replace(" ", "").lower():
            out["package_qc"] = False
        elif "calibrated=true" in text.replace(" ", "").lower():
            out["package_qc"] = True
    meta_path = poly / "data" / "Polymer" / "metadata" / "experiment_metadata.json"
    if meta_path.exists():
        text = meta_path.read_text(encoding="utf-8")
        m = re.search(r'Deflection Sensitivity\\*"\s*:\s*\{\\*"Calibrated\\*"\s*:\s*(true|false)', text)
        if m:
            out["experiment_metadata"] = m.group(1) == "true"
    return out


def deflection_is_uncalibrated(root: Path | None = None) -> bool:
    flags = deflection_calibration_flags(root)
    return any(v is False for v in flags.values())


def _manifest_entries(path: Path) -> dict[str, str]:
    entries = {}
    for line in path.read_text().splitlines():
        if line.strip():
            digest, name = line.split(maxsplit=1)
            entries[name.strip().lstrip("*")] = digest.lower()
    return entries


def package_checks(root: Path | None = None, verify_hashes: bool = True) -> list[PackageFinding]:
    root = Path(root or ingest.data_root())
    findings: list[PackageFinding] = []
    for package in ingest.PACKAGES:
        base = ingest.package_dir(package, root)
        if not base.exists():
            findings.append(PackageFinding(package, "present", "FAIL", f"{base} not found"))
            continue
        manifests = list(base.rglob("SHA256SUMS.txt"))
        qc_path = base / "metadata" / "package_qc.json"
        claims_manifest = qc_path.exists() and "SHA256SUMS" in qc_path.read_text(encoding="utf-8")
        if not manifests:
            status = "WARN" if claims_manifest else "PASS"
            detail = ("package_qc.json says SHA256SUMS.txt covers every file, but the archive ships none; "
                      "Coral-QD verifies against its own data/checksums/files.sha256 instead") if claims_manifest \
                else "no vendor manifest; verified against data/checksums/files.sha256"
            findings.append(PackageFinding(package, "vendor_sha256_manifest", status, detail))
        for manifest in manifests:
            entries = _manifest_entries(manifest)
            bad, missing = [], []
            if verify_hashes:
                for rel, digest in entries.items():
                    path = manifest.parent / rel
                    if not path.exists():
                        missing.append(rel)
                    elif ingest.sha256_file(path) != digest:
                        bad.append(rel)
            status = "FAIL" if bad else ("WARN" if missing else "PASS")
            findings.append(PackageFinding(
                package, "vendor_sha256_manifest", status,
                f"{len(entries)} entries, {len(bad)} mismatched, {len(missing)} missing"))
        for nb in base.glob("*.ipynb"):
            text = nb.read_text(encoding="utf-8")
            m = re.search(r"DATA\s*=\s*ROOT\s*/\s*'data'\s*/\s*'([^']+)'", text)
            if m:
                target = base / "data" / m.group(1)
                findings.append(PackageFinding(
                    package, "starter_notebook_path", "PASS" if target.exists() else "WARN",
                    f"notebook sets DATA = data/{m.group(1)}; "
                    + ("exists" if target.exists() else f"that folder does not exist (package has {sorted(p.name for p in (base / 'data').iterdir())})")))
    flags = deflection_calibration_flags(root)
    findings.append(PackageFinding(
        "FusionScope_Hackathon_Polymer_Dataset_20261202", "deflection_sensitivity_calibration",
        "QUARANTINE" if deflection_is_uncalibrated(root) else "PASS",
        f"package_qc.json calibrated={flags['package_qc']}; experiment_metadata.json Deflection Sensitivity "
        f"Calibrated={flags['experiment_metadata']} -> FIRE stiffness/adhesion/error quarantined"))
    return findings


# --------------------------------------------------------------------------
# Channel checks

def _declared_shape(meta: dict) -> tuple[int, int] | None:
    for key in ("shape", "shape_yx", "shape_yx_pixels", "mask_shape_yx"):
        if key in meta and isinstance(meta[key], (list, tuple)) and len(meta[key]) >= 2:
            return int(meta[key][-2]), int(meta[key][-1])
    return None


def _frame_lines(meta: dict) -> tuple[int | None, int | None]:
    frame = meta.get("frame_info") or meta.get("source_frame_info") or meta.get("frame")
    if isinstance(frame, dict):
        return frame.get("actual_num_lines"), frame.get("num_lines")
    return None, None


def interpretation_for(ch: CalibratedChannel) -> str:
    if ch.modality == "EDS_MAP":
        return "recorded EDS signal, relative only; not a calibrated concentration"
    if ch.modality == "AFM_HEIGHT":
        return "AFM height in um; comparative topography, not a certified height standard"
    if ch.modality == "BSD_SFS_HEIGHT":
        return "vendor BSD shape-from-shading height; comparative only (BSD is an experimental channel)"
    if ch.modality in ("BSD", "BSD_COMPOSITION"):
        return "experimental BSD channel; instrument signal without physical units"
    if ch.modality in DEFLECTION_DERIVED:
        return "deflection-derived FIRE map; relative contrast only because deflection sensitivity is uncalibrated"
    if ch.modality == "MASK":
        return "vendor coordinate-overlap mask; not a validated feature registration"
    return "instrument signal (a.u.)"


def check_channel(ch: CalibratedChannel, uncalibrated_deflection: bool) -> ChannelQC:
    qc = ChannelQC(ch.channel_id, ch.sample, ch.scene, ch.modality, schema=ch.schema_name,
                   um_per_px_x=ch.um_per_px_x, um_per_px_y=ch.um_per_px_y,
                   interpretation=interpretation_for(ch))
    meta = _read_json(Path(ch.sidecar_path))

    declared = _declared_shape(meta)
    if declared is not None and declared != tuple(ch.shape_yx):
        qc.shape_ok = False
        qc.escalate("FAIL", f"rule 1: sidecar shape {declared} != TIFF shape {tuple(ch.shape_yx)}")

    with tifffile.TiffFile(ch.tif_path) as tf:
        qc.dtype = str(tf.series[0].dtype)
    if qc.dtype != "float32" and ch.modality != "MASK":
        qc.escalate("WARN", f"rule 2: TIFF dtype {qc.dtype}, expected float32")

    if not ch.um_per_px_x or not ch.um_per_px_y or not np.isfinite([ch.um_per_px_x, ch.um_per_px_y]).all():
        qc.escalate("FAIL", "rule 3: no physical pixel size (um_per_px)")
    else:
        aniso = abs(ch.um_per_px_y / ch.um_per_px_x - 1.0)
        qc.aspect_anisotropy_pct = round(100 * aniso, 3)
        if aniso > ANISOTROPY_WARN:
            qc.escalate("WARN", f"rule 3: pixel aspect anisotropy {100 * aniso:.2f}% (Y {ch.um_per_px_y:.4f} vs X {ch.um_per_px_x:.4f} um/px)")

    arr = ch.load()
    finite = np.isfinite(arr)
    qc.nan_pct = round(100 * (1 - finite.mean()), 4)
    if qc.nan_pct > 0:
        if ch.derived:
            qc.notes.append(f"{qc.nan_pct:.1f}% NaN outside the resampled field (expected)")
        else:
            empty_rows = int((~finite).all(axis=1).sum())
            where = f"; {empty_rows} scan line(s) entirely empty" if empty_rows else ""
            if qc.nan_pct >= 100:
                qc.escalate("FAIL", "rule 4: layer is entirely NaN (empty export)")
            elif qc.nan_pct > 100 * NAN_FAIL:
                qc.escalate("FAIL", f"rule 4: {qc.nan_pct:.1f}% NaN pixels{where}")
            else:
                qc.escalate("WARN", f"rule 4: {int((~finite).sum())} NaN pixels ({qc.nan_pct:.3f}%){where}")

    values = arr[finite]
    if values.size:
        lo, hi = float(values.min()), float(values.max())
        rng = hi - lo
        if ch.stored_min is not None and ch.stored_max is not None and rng > 0:
            ok = abs(lo - ch.stored_min) <= STORED_RANGE_TOL * rng and abs(hi - ch.stored_max) <= STORED_RANGE_TOL * rng
            qc.stored_range_ok = bool(ok)
            if not ok:
                qc.escalate("WARN", f"rule 5: array range [{lo:.4g}, {hi:.4g}] differs from sidecar [{ch.stored_min:.4g}, {ch.stored_max:.4g}]")
        if rng > 0 and ch.modality not in ("MASK",):
            tol = 1e-6 * rng
            qc.clip_low_pct = round(100 * float(np.mean(values <= lo + tol)), 3)
            qc.clip_high_pct = round(100 * float(np.mean(values >= hi - tol)), 3)
            if ch.modality != "EDS_MAP" and max(qc.clip_low_pct, qc.clip_high_pct) > 100 * CLIP_WARN:
                qc.escalate("WARN", f"rule 6: clipping {qc.clip_low_pct:.2f}% at min, {qc.clip_high_pct:.2f}% at max")

    actual, total = _frame_lines(meta)
    if actual is not None and total and actual < total:
        qc.partial_frame = True
        qc.escalate("WARN", f"rule 7: frame saved with actual_num_lines={actual} of {total} (partially updated snapshot)")

    if ch.modality != "MASK":
        qc.tenengrad = round(tenengrad(arr), 5)
        qc.streak_index = round(streak_index(arr), 4)
        if ch.modality in ("AFM_HEIGHT", "AFM_PHASE") and not ch.derived and qc.streak_index > STREAK_WARN:
            qc.escalate("WARN", f"rule 8: scan-line streak index {qc.streak_index:.2f} (> {STREAK_WARN})")

    if ch.modality in DEFLECTION_DERIVED and uncalibrated_deflection:
        qc.quantitative = False
        qc.escalate("QUARANTINE", "rule 9: deflection sensitivity stored with Calibrated=false "
                                  "(package_qc.json + experiment_metadata.json); FIRE values are provisional")
    if ch.modality in ("EDS_MAP", "BSD", "BSD_COMPOSITION", "MASK"):
        qc.quantitative = ch.modality == "EDS_MAP"
    return qc


DUPLICATE_NCC = 0.95


def duplicate_scan_pairs(catalog: list[CalibratedChannel]) -> list[tuple[CalibratedChannel, CalibratedChannel, float]]:
    """Same-shape primary height channels of one sample that claim different scan widths but hold the same scan."""
    from src.register import duplicate_content

    heights = [c for c in catalog if c.modality == "AFM_HEIGHT" and not c.derived and c.width_um]
    pairs = []
    for i, a in enumerate(heights):
        for b in heights[i + 1:]:
            if a.sample != b.sample or tuple(a.shape_yx) != tuple(b.shape_yx):
                continue
            if abs(a.width_um - b.width_um) / max(a.width_um, b.width_um) < 0.05:
                continue
            ncc = duplicate_content(a, b)
            if ncc > DUPLICATE_NCC:
                pairs.append((a, b, ncc))
    return pairs


def run_qc(catalog: list[CalibratedChannel] | None = None, root: Path | None = None) -> list[ChannelQC]:
    """Rule 10 runs after the per-channel rules: a scan exported twice under two
    different scan widths is flagged on both channels; ``src.register`` decides
    which width the image evidence supports."""
    catalog = catalog if catalog is not None else ingest.load_catalog(root)
    uncal = deflection_is_uncalibrated(root)
    results = [check_channel(ch, uncal) for ch in catalog]
    by_id = {r.channel_id: r for r in results}
    for a, b, ncc in duplicate_scan_pairs(catalog):
        for this, other in ((a, b), (b, a)):
            by_id[this.channel_id].escalate(
                "WARN", f"rule 10: same scan as {other.name} (NCC {ncc:.3f}) but labelled {this.width_um:g} um "
                        f"vs {other.width_um:g} um; see outputs/registration/wire_afm_scale_audit.csv")
    return results


def qc_table(results: list[ChannelQC]):
    import pandas as pd

    rows = []
    for r in results:
        row = asdict(r)
        row["reasons"] = " | ".join(r.reasons)
        row["notes"] = " | ".join(r.notes)
        rows.append(row)
    return pd.DataFrame(rows)


def quarantined_ids(results: list[ChannelQC]) -> set[str]:
    return {r.channel_id for r in results if r.status in ("QUARANTINE", "FAIL")}


# --------------------------------------------------------------------------
# Per-file SHA-256 checksums committed with the repo

def checksum_targets(root: Path | None = None) -> list[Path]:
    root = Path(root or ingest.data_root())
    files = []
    for path in sorted(root.rglob("*")):
        if path.is_file() and path.suffix.lower() in {".tif", ".json"} and "previews" not in path.parts:
            files.append(path)
    return files


def write_file_checksums(root: Path | None = None, out: Path = FILE_CHECKSUMS) -> int:
    root = Path(root or ingest.data_root())
    lines = [f"{ingest.sha256_file(p)}  {p.relative_to(root).as_posix()}" for p in checksum_targets(root)]
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n")
    return len(lines)


def verify_file_checksums(root: Path | None = None, manifest: Path = FILE_CHECKSUMS) -> dict[str, list[str]]:
    root = Path(root or ingest.data_root())
    result = {"ok": [], "mismatch": [], "missing": []}
    for rel, digest in _manifest_entries(manifest).items():
        path = root / rel
        if not path.exists():
            result["missing"].append(rel)
        elif ingest.sha256_file(path) == digest:
            result["ok"].append(rel)
        else:
            result["mismatch"].append(rel)
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="FusionScope metadata/image QC gate")
    parser.add_argument("--write-checksums", action="store_true")
    parser.add_argument("--csv", type=Path, help="write the channel QC table here")
    args = parser.parse_args(argv)
    if args.write_checksums:
        n = write_file_checksums()
        print(f"wrote {n} checksums to {FILE_CHECKSUMS.relative_to(REPO)}")
    results = run_qc()
    table = qc_table(results)
    print(table.groupby(["sample", "status"]).size().to_string())
    findings = package_checks()
    for finding in findings:
        print(f"[{finding.status:10s}] {finding.package}: {finding.check}: {finding.detail}")
    if args.csv:
        import pandas as pd

        args.csv.parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(args.csv, index=False)
        pd.DataFrame([asdict(f) for f in findings]).to_csv(args.csv.with_name("qc_package.csv"), index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
