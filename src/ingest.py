"""Read every FusionScope TIFF export into one ``CalibratedChannel`` schema.

The four Quantum Design archives use four different JSON sidecar layouts:

``brass``       ``frame_info`` (xStart..yEnd) + ``region_info`` + ``units``
``polymer``     ``shape_yx`` + ``source_frame_info`` + ``source_region_info``
``wire``        ``shape_yx_pixels`` + ``scan_width_um`` + ``region_origin_*_um``
``supplement``  ``region`` + ``frame`` + ``channel_metadata`` (Wire_EDS_Supplement, Dec 15)

Derived products that Quantum Design resampled onto the SEM grid (for example
``*_feature_aligned_to_sem``) carry no frame of their own; they inherit the
geometry of their reference grid and are marked ``derived=True``.

Pixel pitch follows the vendor convention written in
``registration_assessment.json``: xStart maps to the first column and xEnd to
the last, so ``um_per_px_x = (xEnd - xStart) / (nx - 1)``.

Array values are never rescaled. Heights stay in micrometres as stored.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from functools import lru_cache
from pathlib import Path
from typing import Literal, Optional

import numpy as np
import tifffile
from pydantic import BaseModel, ConfigDict, Field

REPO = Path(__file__).resolve().parent.parent
DEFAULT_DATA_ROOT = REPO / "data" / "raw"

Sample = Literal["Brass", "Polymer", "Wire"]
Schema = Literal["brass", "polymer", "wire", "supplement", "derived"]
Modality = Literal[
    "SE", "BSD", "BSD_COMPOSITION", "BSD_SFS_HEIGHT", "AFM_HEIGHT", "AFM_PHASE",
    "FIRE_STIFFNESS", "FIRE_ADHESION", "FIRE_ERROR", "EDS_MAP", "MASK",
]

HEIGHT_MODALITIES = ("AFM_HEIGHT", "BSD_SFS_HEIGHT")


class CalibratedChannel(BaseModel):
    """One image channel with physical calibration and provenance."""

    model_config = ConfigDict(frozen=True)

    channel_id: str = Field(description="unique id: <scene>/<file stem>")
    sample: Sample
    scene: str = Field(description="acquisition scene that shares a stage coordinate frame")
    name: str = Field(description="file stem")
    modality: Modality
    quadrant: Optional[Literal["NE", "NW", "SE", "SW"]] = None
    direction: Optional[Literal["trace", "retrace"]] = None
    processing: Literal["raw", "acquired", "processed"] = "raw"
    element: Optional[str] = None
    atomic_number: Optional[int] = None
    afm_mode: Optional[str] = None

    units: str = Field(description="canonical unit string: um, a.u., relative, nN/um, deg, mask")
    units_raw: str = ""
    is_height: bool = False

    shape_yx: tuple[int, int]
    x_start_um: Optional[float] = None
    x_end_um: Optional[float] = None
    y_start_um: Optional[float] = None
    y_end_um: Optional[float] = None
    um_per_px_x: Optional[float] = None
    um_per_px_y: Optional[float] = None
    rotation_deg: float = 0.0
    region_name: str = ""
    region_is_correlated: Optional[bool] = None

    beam_voltage_v: Optional[float] = None
    afm_line_rate_hz: Optional[float] = None
    stored_min: Optional[float] = None
    stored_max: Optional[float] = None

    derived: bool = False
    reference_grid: Optional[str] = None
    calibrated: bool = True
    calibration_note: str = ""

    schema_name: Schema
    tif_path: str
    sidecar_path: str
    package: str

    @property
    def width_um(self) -> Optional[float]:
        if self.x_start_um is None or self.x_end_um is None:
            return None
        return abs(self.x_end_um - self.x_start_um)

    @property
    def height_um(self) -> Optional[float]:
        if self.y_start_um is None or self.y_end_um is None:
            return None
        return abs(self.y_end_um - self.y_start_um)

    @property
    def pixel_aspect(self) -> Optional[float]:
        if not self.um_per_px_x or not self.um_per_px_y:
            return None
        return self.um_per_px_y / self.um_per_px_x

    def load(self) -> np.ndarray:
        return load_array(self.tif_path)

    def extent_um(self) -> tuple[float, float, float, float]:
        """(x0, x1, y0, y1) of first/last pixel centres in stage micrometres."""
        return (self.x_start_um, self.x_end_um, self.y_start_um, self.y_end_um)


@lru_cache(maxsize=48)
def _load_cached(path: str) -> np.ndarray:
    arr = tifffile.imread(path)
    if arr.ndim == 3 and arr.shape[0] == 1:
        arr = arr[0]
    arr = np.asarray(arr, dtype=np.float32)
    arr.setflags(write=False)
    return arr


def load_array(path: str | Path) -> np.ndarray:
    return _load_cached(str(path))


def data_root() -> Path:
    return Path(os.environ.get("CORAL_QD_DATA", DEFAULT_DATA_ROOT))


def sha256_file(path: str | Path, chunk: int = 1 << 22) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while block := handle.read(chunk):
            digest.update(block)
    return digest.hexdigest()


# --------------------------------------------------------------------------
# Unit and name normalization

def canonical_units(raw: str, modality: str) -> str:
    text = (raw or "").strip()
    low = text.lower().replace("\u00b5", "u").replace("micro", "u").replace("µ", "u")
    if modality == "MASK":
        return "mask"
    if modality == "EDS_MAP":
        return "relative"
    if modality in HEIGHT_MODALITIES:
        if low.startswith("um") or low in {"um", "inherited from original afm channel; see source tiff sidecar"}:
            return "um"
        if "inherited" in low:
            return "um"
        return "um" if low == "" and modality == "BSD_SFS_HEIGHT" else (low or "a.u.")
    if modality == "FIRE_STIFFNESS":
        return "nN/um"
    if modality == "FIRE_ERROR":
        return "um" if low.startswith("um") else (low or "a.u.")
    if modality == "FIRE_ADHESION":
        return "nN" if "n" in low else (low or "a.u.")
    if modality == "AFM_PHASE":
        return "deg" if "deg" in low or "°" in text else (low or "a.u.")
    return "a.u."


_QUAD = re.compile(r"bsd_(ne|nw|se|sw)(?:_|$)", re.IGNORECASE)
_ELEMENT_FROM_NAME = [
    re.compile(r"element_map_Z(\d+)_([A-Z][a-z]?)"),
    re.compile(r"eds_([A-Z][a-z]?)_"),
    re.compile(r"r\d+_eds_([A-Z][a-z]?)$"),
]
_SYMBOL_Z = {
    "C": 6, "N": 7, "O": 8, "Ne": 10, "Mg": 12, "Al": 13, "Si": 14, "Sc": 21, "Ti": 22,
    "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Nb": 41, "Rh": 45, "Sn": 50,
    "Xe": 54, "Ta": 73,
}


def classify_name(stem: str) -> dict:
    low = stem.lower()
    info: dict = {"direction": None, "processing": "raw", "quadrant": None, "element": None,
                  "atomic_number": None, "afm_mode": None}
    if "retrace" in low:
        info["direction"] = "retrace"
    elif "trace" in low:
        info["direction"] = "trace"
    if "processed" in low:
        info["processing"] = "processed"
    elif "acquired" in low:
        info["processing"] = "acquired"

    if "mask" in low:
        modality = "MASK"
    elif (m := _QUAD.search(low)) is not None:
        modality = "BSD"
        info["quadrant"] = m.group(1).upper()
    elif "composition" in low:
        modality = "BSD_COMPOSITION"
    elif "shape_from_shading" in low or low.startswith("bsd_height"):
        modality = "BSD_SFS_HEIGHT"
    elif low.startswith("fire_topography"):
        modality = "AFM_HEIGHT"
        info["afm_mode"] = "FIRE"
    elif low.startswith("fire_stiffness"):
        modality = "FIRE_STIFFNESS"
    elif low.startswith("fire_adhesion"):
        modality = "FIRE_ADHESION"
    elif low.startswith("fire_error"):
        modality = "FIRE_ERROR"
    elif "afm_phase" in low:
        modality = "AFM_PHASE"
    elif "afm_height" in low or "afm_topography" in low:
        modality = "AFM_HEIGHT"
    elif "eds" in low or "element_map" in low:
        modality = "EDS_MAP"
        for pattern in _ELEMENT_FROM_NAME:
            if (m := pattern.search(stem)) is not None:
                symbol = m.group(m.lastindex)
                info["element"] = symbol
                info["atomic_number"] = _SYMBOL_Z.get(symbol)
                break
    elif "sem" in low or low.startswith("se_"):
        modality = "SE"
    else:
        raise ValueError(f"cannot classify channel name {stem!r}")
    info["modality"] = modality
    return info


# --------------------------------------------------------------------------
# Sidecar schema detection and parsing

def detect_schema(meta: dict) -> Schema:
    if "frame_info" in meta and "region_info" in meta:
        return "brass"
    if "source_frame_info" in meta:
        return "polymer"
    if "shape_yx_pixels" in meta and "scan_width_um" in meta:
        return "wire"
    if "frame" in meta and "region" in meta:
        return "supplement"
    if "registration_transform" in meta or "reference_grid" in meta:
        return "derived"
    if "overlap_um" in meta or "mask_shape_yx" in meta or "registration_status" in meta:
        return "derived"
    raise ValueError("unrecognized FusionScope sidecar schema; keys=" + ",".join(sorted(meta)[:12]))


def _frame_geometry(frame: dict, shape: tuple[int, int]) -> dict:
    ny, nx = shape
    xs, xe, ys, ye = (float(frame[k]) for k in ("xStart", "xEnd", "yStart", "yEnd"))
    return {
        "x_start_um": xs, "x_end_um": xe, "y_start_um": ys, "y_end_um": ye,
        "um_per_px_x": abs(xe - xs) / max(nx - 1, 1),
        "um_per_px_y": abs(ye - ys) / max(ny - 1, 1),
        "rotation_deg": float(frame.get("rotation") or 0.0),
    }


def _first_raw_meta(frame: dict) -> dict:
    for key in sorted(k for k in frame if k.startswith("meta_data_raw_")):
        value = frame[key]
        if isinstance(value, dict) and value:
            return value
    return {}


def _acquisition(raw: dict) -> dict:
    out = {}
    if raw.get("beamVoltage") is not None:
        out["beam_voltage_v"] = float(raw["beamVoltage"])
    if raw.get("afm_lineFrequency") is not None:
        out["afm_line_rate_hz"] = float(raw["afm_lineFrequency"])
    return out


def parse_sidecar(meta: dict, shape: tuple[int, int]) -> dict:
    """Return the schema-independent fields a sidecar provides."""
    schema = detect_schema(meta)
    out: dict = {"schema_name": schema}
    if schema == "brass":
        frame, region = meta["frame_info"], meta["region_info"]
        out.update(_frame_geometry(frame, shape))
        out["units_raw"] = str(meta.get("units", ""))
        out["region_name"] = region.get("regionName", "")
        out["region_is_correlated"] = bool(region.get("regionIsCorrelated"))
        rng = meta.get("dataset_attributes", {}).get("IMAGE_MINMAXRANGE")
        if rng:
            out["stored_min"], out["stored_max"] = float(rng[0]), float(rng[1])
        out.update(_acquisition(_first_raw_meta(frame)))
    elif schema == "polymer":
        frame, region = meta["source_frame_info"], meta["source_region_info"]
        out.update(_frame_geometry(frame, shape))
        out["units_raw"] = str(meta.get("units", ""))
        out["region_name"] = region.get("regionName", "")
        out["region_is_correlated"] = bool(region.get("regionIsCorrelated"))
        out["stored_min"], out["stored_max"] = meta.get("stored_min"), meta.get("stored_max")
        out.update(_acquisition(_first_raw_meta(frame)))
    elif schema == "wire":
        ny, nx = shape
        x0, y0 = float(meta["region_origin_x_um"]), float(meta["region_origin_y_um"])
        w, h = float(meta["scan_width_um"]), float(meta["scan_height_um"])
        out.update({
            "x_start_um": x0, "x_end_um": x0 + w, "y_start_um": y0, "y_end_um": y0 + h,
            "um_per_px_x": w / max(nx - 1, 1), "um_per_px_y": h / max(ny - 1, 1),
            "rotation_deg": float(meta.get("region_rotation_angle") or 0.0),
        })
        out["units_raw"] = str(meta.get("signal_units", ""))
        out["region_name"] = meta.get("region_name", "")
        out["region_is_correlated"] = bool(meta.get("region_is_correlated_flag"))
        out["stored_min"], out["stored_max"] = meta.get("stored_min"), meta.get("stored_max")
        if meta.get("element"):
            out["element"] = meta["element"]
            out["atomic_number"] = meta.get("atomic_number")
    elif schema == "supplement":
        frame, region = meta["frame"], meta["region"]
        out.update(_frame_geometry(frame, shape))
        out["units_raw"] = str(meta.get("units", ""))
        out["region_name"] = region.get("regionName", "")
        out["region_is_correlated"] = bool(region.get("regionIsCorrelated"))
        out.update(_acquisition(meta.get("channel_metadata") or {}))
    else:
        out["units_raw"] = str(meta.get("units", ""))
        out["reference_grid"] = meta.get("reference_grid")
    return out


# --------------------------------------------------------------------------
# Package layout

PACKAGES = {
    "FusionScope_Hackathon_Brass_Dataset_20261202": "Brass",
    "FusionScope_Hackathon_Polymer_Dataset_20261202": "Polymer",
    "FusionScope_Hackathon_Superconducting_Wire_Dataset_20261202_shortpaths": "Wire",
    "Wire_EDS_Supplement_20261215": "Wire",
}


def scene_for(package: str, rel: Path, meta: dict) -> str:
    parts = [p.lower() for p in rel.parts]
    if package.startswith("Wire_EDS_Supplement"):
        top = rel.parts[0]
        return {"ring1_200um": "wire_supp_200um", "ring2_440um": "wire_supp_440um",
                "survey": "wire_supp_survey"}.get(top, "wire_supp_" + top)
    if "Brass" in package:
        return "brass_survey" if "optional_survey" in parts else "brass_main"
    if "Polymer" in package:
        return "polymer_broad" if "broad_area" in parts else "polymer_fine"
    role = str(meta.get("sample_role", ""))
    if "700" in role:
        return "wire_700um"
    return "wire_60um"


def _sidecar_for(tif: Path) -> Path:
    return tif.with_suffix(".json")


def discover(root: Path | None = None) -> list[Path]:
    root = Path(root or data_root())
    if not root.exists():
        raise FileNotFoundError(
            f"No data under {root}. Run `python scripts/download_data.py` first "
            "or point CORAL_QD_DATA at the unpacked archives."
        )
    tifs = sorted(p for p in root.rglob("*.tif") if "previews" not in p.parts)
    return tifs


def _package_of(tif: Path, root: Path) -> tuple[str, Path]:
    rel = tif.relative_to(root)
    package = rel.parts[0]
    inner = Path(*rel.parts[1:])
    for marker in ("data",):
        if marker in inner.parts:
            idx = inner.parts.index(marker)
            inner = Path(*inner.parts[idx + 2:])
            break
    return package, inner


def _tif_shape(path: Path) -> tuple[int, int]:
    with tifffile.TiffFile(path) as tf:
        shape = tf.series[0].shape
    shape = tuple(int(s) for s in shape if s != 1) if len(shape) > 2 else tuple(int(s) for s in shape)
    return shape[-2], shape[-1]


def build_channel(tif: Path, root: Path, reference: dict | None = None) -> CalibratedChannel:
    package, inner = _package_of(tif, root)
    sample = PACKAGES.get(package)
    if sample is None:
        raise ValueError(f"{tif} is not inside a known Quantum Design package")
    sidecar = _sidecar_for(tif)
    meta = json.loads(sidecar.read_text(encoding="utf-8"))
    shape = _tif_shape(tif)
    info = classify_name(tif.stem)
    parsed = parse_sidecar(meta, shape)
    scene = scene_for(package, inner, meta)

    fields = {**info, **{k: v for k, v in parsed.items() if v is not None}}
    if fields.get("element") and not fields.get("atomic_number"):
        fields["atomic_number"] = _SYMBOL_Z.get(fields["element"])
    derived = parsed["schema_name"] == "derived" or "aligned_to_sem" in tif.stem or "on_sem_grid" in tif.stem
    fields["derived"] = derived
    if parsed["schema_name"] == "derived" and reference:
        ref = reference.get((scene, shape))
        if ref is not None:
            for key in ("x_start_um", "x_end_um", "y_start_um", "y_end_um", "um_per_px_x", "um_per_px_y", "rotation_deg"):
                fields[key] = getattr(ref, key)
            fields["reference_grid"] = fields.get("reference_grid") or ref.channel_id

    modality = fields["modality"]
    units = canonical_units(fields.get("units_raw", ""), modality)
    return CalibratedChannel(
        channel_id=f"{scene}/{tif.stem}",
        sample=sample,
        scene=scene,
        name=tif.stem,
        units=units,
        is_height=modality in HEIGHT_MODALITIES and units == "um",
        shape_yx=shape,
        tif_path=str(tif),
        sidecar_path=str(sidecar),
        package=package,
        **{k: v for k, v in fields.items() if k in CalibratedChannel.model_fields and k not in {"units"}},
    )


_REFERENCE_PREFERENCE = ("SE", "BSD", "AFM_HEIGHT")


def _reference_grid_channels(channels: list[CalibratedChannel]) -> dict[tuple[str, tuple[int, int]], CalibratedChannel]:
    """Map (scene, shape) to the channel whose grid a derived product was resampled onto."""
    refs: dict[tuple[str, tuple[int, int]], CalibratedChannel] = {}
    for modality in _REFERENCE_PREFERENCE:
        for ch in channels:
            if ch.modality == modality and ch.x_start_um is not None and not ch.derived:
                refs.setdefault((ch.scene, ch.shape_yx), ch)
    return refs


@lru_cache(maxsize=4)
def _load_catalog_cached(root: str) -> tuple[CalibratedChannel, ...]:
    root_path = Path(root)
    tifs = discover(root_path)
    first: list[CalibratedChannel] = []
    pending: list[Path] = []
    for tif in tifs:
        meta = json.loads(_sidecar_for(tif).read_text(encoding="utf-8"))
        if detect_schema(meta) == "derived":
            pending.append(tif)
        else:
            first.append(build_channel(tif, root_path))
    refs = _reference_grid_channels(first)
    second = [build_channel(tif, root_path, refs) for tif in pending]
    return tuple(first + second)


def load_catalog(root: Path | None = None) -> list[CalibratedChannel]:
    """Every TIFF channel in the four archives, as CalibratedChannel objects."""
    return list(_load_catalog_cached(str(Path(root or data_root()).resolve())))


def find(catalog: list[CalibratedChannel], scene: str, name: str) -> CalibratedChannel:
    for ch in catalog:
        if ch.scene == scene and ch.name == name:
            return ch
    raise KeyError(f"{scene}/{name}")


def package_dir(sample_package: str, root: Path | None = None) -> Path:
    root = Path(root or data_root())
    base = root / sample_package
    nested = base / sample_package
    if nested.exists():
        return nested
    if sample_package.startswith("FusionScope_Hackathon_Superconducting"):
        return base / "Wire_Dataset"
    return base


def catalog_table(catalog: list[CalibratedChannel]):
    import pandas as pd

    rows = []
    for ch in catalog:
        rows.append({
            "channel_id": ch.channel_id, "sample": ch.sample, "scene": ch.scene, "modality": ch.modality,
            "quadrant": ch.quadrant, "direction": ch.direction, "processing": ch.processing,
            "element": ch.element, "units": ch.units, "units_raw": ch.units_raw, "ny": ch.shape_yx[0],
            "nx": ch.shape_yx[1], "width_um": ch.width_um, "height_um": ch.height_um,
            "um_per_px_x": ch.um_per_px_x, "um_per_px_y": ch.um_per_px_y,
            "x_start_um": ch.x_start_um, "y_start_um": ch.y_start_um, "schema": ch.schema_name,
            "derived": ch.derived, "region_name": ch.region_name,
            "region_is_correlated": ch.region_is_correlated, "beam_voltage_v": ch.beam_voltage_v,
        })
    return pd.DataFrame(rows)
