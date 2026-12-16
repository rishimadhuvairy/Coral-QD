"""Form, bow/warp and areal roughness of a height map.

Definitions follow the wafer and areal-texture standards, applied as the same
mathematics on a micro-field height map:

* **Bow** (after SEMI MF534): deviation of the surface centre from the reference plane
  through three points at 120 degrees on a circle of 0.9 x the inscribed radius.
  Positive = convex (centre above the plane).
* **Warp** (after SEMI MF1390): peak-to-valley deviation of the surface from its
  least-squares reference plane.
* **Radii of curvature** Rx, Ry from a least-squares quadratic form fit.
* **ISO 25178 areal parameters** Sa, Sq, Sz (= Sp + Sv), Ssk, Sku on the S-L surface:
  the F-operator removes a 2nd-order polynomial form; an optional Gaussian L-filter
  removes waviness longer than ``lc_um``.

The input is a height map in micrometres with its pixel pitch. Outputs are in nm
(heights) and mm (radii). These are comparative metrics on AFM or reconstructed
height, not certified values.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage


def _grid(shape, pitch_um):
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]].astype(np.float64)
    return xx * pitch_um, yy * pitch_um


def fit_plane(z: np.ndarray, pitch_um: float, mask: np.ndarray | None = None):
    mask = np.isfinite(z) if mask is None else mask & np.isfinite(z)
    x, y = _grid(z.shape, pitch_um)
    A = np.c_[x[mask], y[mask], np.ones(int(mask.sum()))]
    coef, *_ = np.linalg.lstsq(A, z[mask], rcond=None)
    return coef, coef[0] * x + coef[1] * y + coef[2]


def fit_quadratic(z: np.ndarray, pitch_um: float, mask: np.ndarray | None = None):
    mask = np.isfinite(z) if mask is None else mask & np.isfinite(z)
    x, y = _grid(z.shape, pitch_um)
    x = x - x[mask].mean()
    y = y - y[mask].mean()
    terms = [x * x, y * y, x * y, x, y, np.ones_like(x)]
    A = np.stack([t[mask] for t in terms], axis=1)
    coef, *_ = np.linalg.lstsq(A, z[mask], rcond=None)
    surface = sum(c * t for c, t in zip(coef, terms))
    return coef, surface


def bow_um(z: np.ndarray, pitch_um: float, smooth_um: float = 0.5) -> float:
    zz = np.where(np.isfinite(z), z, np.nanmedian(z))
    zz = ndimage.gaussian_filter(zz, max(smooth_um / pitch_um, 0.5))
    ny, nx = z.shape
    cy, cx = (ny - 1) / 2, (nx - 1) / 2
    radius = 0.9 * min(cy, cx)
    pts = []
    for ang in (90, 210, 330):
        t = np.deg2rad(ang)
        r, c = cy - radius * np.sin(t), cx + radius * np.cos(t)
        pts.append((c * pitch_um, r * pitch_um, ndimage.map_coordinates(zz, [[r], [c]], order=1)[0]))
    p = np.array(pts)
    normal = np.cross(p[1] - p[0], p[2] - p[0])
    if abs(normal[2]) < 1e-15:
        return float("nan")
    zc = ndimage.map_coordinates(zz, [[cy], [cx]], order=1)[0]
    plane_c = p[0][2] - (normal[0] * (cx * pitch_um - p[0][0]) + normal[1] * (cy * pitch_um - p[0][1])) / normal[2]
    return float(zc - plane_c)


def warp_um(z: np.ndarray, pitch_um: float) -> float:
    _, plane = fit_plane(z, pitch_um)
    d = z - plane
    return float(np.nanmax(d) - np.nanmin(d))


def curvature_radii_mm(z: np.ndarray, pitch_um: float) -> tuple[float, float]:
    coef, _ = fit_quadratic(z, pitch_um)
    a, b = coef[0], coef[1]
    def radius(c):
        r = 1.0 / (2 * c) / 1000 if abs(c) > 1e-15 else float("inf")
        return float("inf") if abs(r) > FLAT_RADIUS_MM else float(r)

    return radius(a), radius(b)


FLAT_RADIUS_MM = 1e6


def sl_surface(z: np.ndarray, pitch_um: float, lc_um: float | None = None) -> np.ndarray:
    _, form = fit_quadratic(z, pitch_um)
    s = z - form
    if lc_um:
        fill = np.where(np.isfinite(s), s, 0.0)
        # ISO 16610-61 Gaussian: sigma = lc * sqrt(ln2 / 2) / pi
        sigma_px = lc_um * np.sqrt(np.log(2) / 2) / np.pi / pitch_um
        s = s - ndimage.gaussian_filter(fill, sigma_px)
    return s


def areal_roughness_nm(z: np.ndarray, pitch_um: float, lc_um: float | None = None) -> dict:
    s = sl_surface(z, pitch_um, lc_um)
    v = s[np.isfinite(s)]
    v = v - v.mean()
    sq = float(np.sqrt(np.mean(v ** 2)))
    return {
        "Sa_nm": 1000 * float(np.mean(np.abs(v))),
        "Sq_nm": 1000 * sq,
        "Sp_nm": 1000 * float(v.max()),
        "Sv_nm": 1000 * float(-v.min()),
        "Sz_nm": 1000 * float(v.max() - v.min()),
        "Ssk": float(np.mean(v ** 3) / sq ** 3) if sq > 0 else 0.0,
        "Sku": float(np.mean(v ** 4) / sq ** 4) if sq > 0 else 0.0,
    }


def tilt_urad(z: np.ndarray, pitch_um: float) -> tuple[float, float]:
    coef, _ = fit_plane(z, pitch_um)
    return float(1e6 * np.arctan(coef[0])), float(1e6 * np.arctan(coef[1]))


def measure(z: np.ndarray, pitch_um: float, lc_um: float | None = None) -> dict:
    """All form and texture metrics for one height map (um in, nm / mm out)."""
    rx, ry = curvature_radii_mm(z, pitch_um)
    tx, ty = tilt_urad(z, pitch_um)
    out = {
        "field_um": round(z.shape[1] * pitch_um, 2),
        "pitch_nm": 1000 * pitch_um,
        "tilt_x_urad": tx, "tilt_y_urad": ty,
        "bow_nm": 1000 * bow_um(z, pitch_um),
        "warp_pv_nm": 1000 * warp_um(z, pitch_um),
        "Rx_mm": rx, "Ry_mm": ry,
    }
    out.update(areal_roughness_nm(z, pitch_um, lc_um))
    return out


HEIGHT_MAPS = (
    ("Brass", "brass_main", "afm_height_trace_processed", "AFM trace (processed)"),
    ("Brass", "brass_main", "afm_height_retrace_processed", "AFM retrace (processed)"),
    ("Brass", "brass_main", "afm_height_trace_acquired", "AFM trace (acquired, unlevelled)"),
    ("Brass", "brass_main", "height_shape_from_shading_processed", "Vendor BSD shape-from-shading"),
    ("Polymer", "polymer_fine", "afm_topography_trace_processed", "AFM trace (processed)"),
    ("Polymer", "polymer_fine", "afm_topography_retrace_processed", "AFM retrace (processed)"),
    ("Polymer", "polymer_fine", "fire_topography_trace_processed", "FIRE-mode topography trace"),
    ("Polymer", "polymer_fine", "bsd_height_shape_from_shading", "Vendor BSD shape-from-shading"),
    ("Polymer", "polymer_broad", "afm_topography_trace", "AFM trace, broad area"),
    ("Wire", "wire_60um", "afm_topography_retrace_20um_500px", "AFM retrace, 20 um field"),
)


def run_all(catalog=None, ps_results: dict | None = None, out_dir=None, lc_um: float = 5.0):
    import pandas as pd
    from pathlib import Path

    from src import ingest

    catalog = catalog if catalog is not None else ingest.load_catalog()
    rows = []
    for sample, scene, name, label in HEIGHT_MAPS:
        ch = ingest.find(catalog, scene, name)
        z = ch.load()
        pitch = 0.5 * (ch.um_per_px_x + ch.um_per_px_y)
        rows.append({"sample": sample, "source": label, "channel_id": ch.channel_id,
                     "L_filter_um": lc_um, **measure(z, pitch, lc_um)})
    if ps_results:
        for sample, ev in ps_results.items():
            z = np.where(ev["valid"], ev["height_um"], np.nan)
            rows.append({"sample": sample, "source": "Coral-QD BSD Frankot-Chellappa (2-parameter)",
                         "channel_id": f"derived/{sample}/bsd_fc", "L_filter_um": lc_um,
                         **measure(_crop_finite(z), ev["data"].pitch_um, lc_um)})
    table = pd.DataFrame(rows)
    if out_dir is not None:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        table.round(4).to_csv(out_dir / "surface_metrology.csv", index=False)
    return table


def _crop_finite(z: np.ndarray) -> np.ndarray:
    rows = np.where(np.isfinite(z).any(axis=1))[0]
    cols = np.where(np.isfinite(z).any(axis=0))[0]
    return z[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]


if __name__ == "__main__":
    import pandas as pd

    from src import ingest, photometric_stereo

    pd.set_option("display.width", 250)
    ps = photometric_stereo.run_all(out_dir=ingest.REPO / "outputs" / "surface")
    t = run_all(ps_results=ps["samples"], out_dir=ingest.REPO / "outputs" / "surface")
    print(t.drop(columns=["channel_id"]).round(2).to_string(index=False))
