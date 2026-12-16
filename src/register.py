"""Stage-coordinate prior plus image-based sub-pixel registration between channels.

For each pair (fixed, moving):

1. Both channels are resampled to one isotropic pitch (the coarser of the two),
   using each channel's own X and Y um/px, so pixel-aspect anisotropy is removed.
2. The stage prior places the moving image where its saved xStart/yStart say it is.
3. A masked normalized cross-correlation (Padfield 2012, computed with FFTs) searches
   for the translation that best matches the two images, allowing partial overlap.
   The image representation is chosen per pair: height vs height, intensity vs
   intensity, or gradient magnitude for cross-modal pairs.
4. ECC (OpenCV ``findTransformECC``, translation model) refines the match to sub-pixel.
5. Uncertainty: the overlap is split into 2 x 2 blocks, each block is refined on its
   own, and the spread of the block estimates (standard error) is combined in
   quadrature with the disagreement between ECC and upsampled phase correlation.

The reported **stage offset** is the image-measured correction to the stage prior,
in micrometres; the **registration uncertainty** is in nanometres. These are
comparisons between two instruments' coordinate frames. They are not a certified
registration: the organizers state that saved coordinates "do not independently
certify pixelwise registration".
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import cv2
import numpy as np
from numpy.fft import fft2, ifft2
from scipy import ndimage
from skimage.registration import phase_cross_correlation

from src import ingest
from src.ingest import CalibratedChannel

MAX_GRID = 1600


# --------------------------------------------------------------------------
# Resampling and representations

def resample_to_pitch(ch: CalibratedChannel, pitch_um: float, arr: np.ndarray | None = None) -> np.ndarray:
    """Resample a channel to an isotropic pitch (um/px), first pixel centre kept fixed."""
    arr = ch.load() if arr is None else arr
    ny, nx = arr.shape
    out_ny = int(round((ny - 1) * ch.um_per_px_y / pitch_um)) + 1
    out_nx = int(round((nx - 1) * ch.um_per_px_x / pitch_um)) + 1
    rows = np.arange(out_ny) * pitch_um / ch.um_per_px_y
    cols = np.arange(out_nx) * pitch_um / ch.um_per_px_x
    finite = np.isfinite(arr)
    filled = np.where(finite, arr, np.nanmedian(arr) if finite.any() else 0.0).astype(np.float32)
    shrink = pitch_um / min(ch.um_per_px_x, ch.um_per_px_y)
    if shrink > 1.5:
        filled = ndimage.gaussian_filter(filled, sigma=0.5 * shrink)
    rr, cc = np.meshgrid(rows, cols, indexing="ij")
    out = ndimage.map_coordinates(filled, [rr, cc], order=1, mode="nearest").astype(np.float32)
    valid = ndimage.map_coordinates(finite.astype(np.float32), [rr, cc], order=1, mode="constant", cval=0.0) > 0.5
    out[~valid] = np.nan
    return out


def _zscore(a: np.ndarray, mask: np.ndarray) -> np.ndarray:
    vals = a[mask]
    if vals.size == 0:
        return np.zeros_like(a)
    out = (a - vals.mean()) / (vals.std() + 1e-12)
    out[~mask] = 0.0
    return out.astype(np.float32)


def representation(img: np.ndarray, kind: str, pitch_um: float, highpass_um: float = 4.0, smooth_um: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Return (image, mask) prepared for matching."""
    mask = np.isfinite(img)
    a = np.where(mask, img, np.nanmedian(img) if mask.any() else 0.0).astype(np.float32)
    if smooth_um > 0:
        a = ndimage.gaussian_filter(a, smooth_um / pitch_um)
    if kind in ("height", "intensity", "inverted"):
        if highpass_um > 0:
            a = a - ndimage.gaussian_filter(a, highpass_um / pitch_um)
        if kind == "inverted":
            a = -a
    elif kind == "gradient":
        a = ndimage.gaussian_filter(a, max(1.0, 0.1 / pitch_um))
        a = np.hypot(ndimage.sobel(a, 0), ndimage.sobel(a, 1))
    else:
        raise ValueError(kind)
    mask = ndimage.binary_erosion(mask, iterations=2) if mask.sum() > 100 else mask
    return _zscore(a, mask), mask


# --------------------------------------------------------------------------
# Masked normalized cross-correlation (Padfield, IEEE TIP 2012)

def masked_ncc(fixed: np.ndarray, fmask: np.ndarray, moving: np.ndarray, mmask: np.ndarray, min_overlap: float):
    """NCC for every integer translation of ``moving`` relative to ``fixed``.

    Returns (ncc, overlap_px, offset): ncc[i, j] is the correlation when moving's
    top-left pixel sits at fixed pixel (i - offset[0], j - offset[1]).
    """
    fy, fx = fixed.shape
    my, mx = moving.shape
    shape = (fy + my - 1, fx + mx - 1)
    f = np.zeros(shape); f[:fy, :fx] = fixed * fmask
    fm = np.zeros(shape); fm[:fy, :fx] = fmask
    m = np.zeros(shape); m[:my, :mx] = (moving * mmask)[::-1, ::-1]
    mm = np.zeros(shape); mm[:my, :mx] = mmask[::-1, ::-1]
    F, FM, M, MM = fft2(f), fft2(fm), fft2(m), fft2(mm)
    f2 = np.zeros(shape); f2[:fy, :fx] = (fixed * fmask) ** 2
    m2 = np.zeros(shape); m2[:my, :mx] = ((moving * mmask) ** 2)[::-1, ::-1]
    F2, M2 = fft2(f2), fft2(m2)
    overlap = np.round(np.real(ifft2(FM * MM)))
    overlap = np.maximum(overlap, 1)
    sum_f = np.real(ifft2(F * MM))
    sum_m = np.real(ifft2(M * FM))
    num = np.real(ifft2(F * M)) - sum_f * sum_m / overlap
    var_f = np.real(ifft2(F2 * MM)) - sum_f ** 2 / overlap
    var_m = np.real(ifft2(M2 * FM)) - sum_m ** 2 / overlap
    denom = np.sqrt(np.maximum(var_f, 0) * np.maximum(var_m, 0))
    with np.errstate(invalid="ignore", divide="ignore"):
        ncc = np.where(denom > 1e-9, num / denom, 0.0)
    need = min_overlap * min(fmask.sum(), mmask.sum())
    ncc[overlap < need] = -1.0
    ncc = np.clip(ncc, -1, 1)
    return ncc, overlap, (my - 1, mx - 1)


# --------------------------------------------------------------------------
# Sub-pixel refinement

def _overlap_crops(F, Fm, M, Mm, top: int, left: int):
    fy, fx = F.shape
    my, mx = M.shape
    y0, x0 = max(top, 0), max(left, 0)
    y1, x1 = min(top + my, fy), min(left + mx, fx)
    if y1 - y0 < 16 or x1 - x0 < 16:
        return None
    fs = (slice(y0, y1), slice(x0, x1))
    ms = (slice(y0 - top, y1 - top), slice(x0 - left, x1 - left))
    return F[fs], Fm[fs], M[ms], Mm[ms]


def ecc_translation(a: np.ndarray, b: np.ndarray, mask: np.ndarray) -> tuple[float, float, float] | None:
    """Sub-pixel (dy, dx) that moves b onto a, plus the ECC correlation."""
    warp = np.eye(2, 3, dtype=np.float32)
    crit = (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 200, 1e-6)
    try:
        cc, warp = cv2.findTransformECC(a.astype(np.float32), b.astype(np.float32), warp,
                                        cv2.MOTION_TRANSLATION, crit, mask.astype(np.uint8), 3)
    except cv2.error:
        return None
    return float(warp[1, 2]), float(warp[0, 2]), float(cc)


def _half_block_estimates(fa: np.ndarray, mb: np.ndarray, joint: np.ndarray) -> list[tuple[float, float]]:
    """ECC shift in the left, right, top and bottom halves of the joint overlap.

    Opposite halves are disjoint, so the four estimates form two independent pairs;
    the standard error divides the spread by sqrt(n/2).
    """
    rows = np.where(joint.any(axis=1))[0]
    cols = np.where(joint.any(axis=0))[0]
    if rows.size < 32 or cols.size < 32:
        return []
    r0, r1, c0, c1 = rows[0], rows[-1] + 1, cols[0], cols[-1] + 1
    rm, cm = (r0 + r1) // 2, (c0 + c1) // 2
    halves = [(slice(r0, r1), slice(c0, cm)), (slice(r0, r1), slice(cm, c1)),
              (slice(r0, rm), slice(c0, c1)), (slice(rm, r1), slice(c0, c1))]
    out = []
    for ys, xs in halves:
        jm = joint[ys, xs]
        if jm.mean() < 0.3 or min(jm.shape) < 16:
            continue
        est = ecc_translation(fa[ys, xs], mb[ys, xs], jm)
        # Shifts of a few pixels are the local refinement and always count.
        # Larger shifts count only when ECC still locks (correlation at least
        # 0.55): that is real distortion, and it belongs in the uncertainty.
        # A runaway lock does not. One broad-area polymer half ran off by 8 um.
        if est is None:
            continue
        small = abs(est[0]) < 5 and abs(est[1]) < 5
        locked = max(abs(est[0]), abs(est[1])) < 16 and est[2] >= 0.55
        if small or locked:
            out.append((est[0], est[1]))
    return out


def pcc_translation(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    win = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    shift, _, _ = phase_cross_correlation(a * win, b * win, upsample_factor=20, normalization=None)
    return float(-shift[0]), float(-shift[1])


# --------------------------------------------------------------------------
# Results

@dataclass
class RegistrationResult:
    pair_id: str
    sample: str
    fixed_id: str
    moving_id: str
    representation: str
    pitch_um: float
    prior_top_left_px: tuple[float, float]
    found_top_left_px: tuple[float, float]
    stage_offset_um: tuple[float, float]
    sigma_nm: tuple[float, float]
    ncc_at_prior: float
    ncc_registered: float
    overlap_fraction: float
    ecc_cc: float | None
    method_gap_nm: float
    block_shifts_px: list[tuple[float, float]] = field(default_factory=list)
    status: str = "registered"
    note: str = ""

    @property
    def stage_offset_nm(self) -> tuple[float, float]:
        return (1000 * self.stage_offset_um[0], 1000 * self.stage_offset_um[1])

    @property
    def offset_magnitude_um(self) -> float:
        return float(np.hypot(*self.stage_offset_um))

    @property
    def sigma_total_nm(self) -> float:
        return float(np.hypot(*self.sigma_nm))

    def row(self) -> dict:
        d = asdict(self)
        d["stage_offset_dx_um"], d["stage_offset_dy_um"] = self.stage_offset_um
        d["sigma_x_nm"], d["sigma_y_nm"] = self.sigma_nm
        d["sigma_total_nm"] = self.sigma_total_nm
        d["offset_magnitude_um"] = self.offset_magnitude_um
        d["prior_top_left_px"] = str(tuple(round(v, 2) for v in self.prior_top_left_px))
        d["found_top_left_px"] = str(tuple(round(v, 2) for v in self.found_top_left_px))
        d["block_shifts_px"] = ";".join(f"{a:.2f},{b:.2f}" for a, b in self.block_shifts_px)
        for k in ("stage_offset_um", "sigma_nm"):
            d.pop(k)
        return d


def choose_pitch(fixed: CalibratedChannel, moving: CalibratedChannel, pitch_um: float | None) -> float:
    if pitch_um:
        return pitch_um
    pitch = max(fixed.um_per_px_x, fixed.um_per_px_y, moving.um_per_px_x, moving.um_per_px_y)
    span = max(fixed.width_um, fixed.height_um, moving.width_um, moving.height_um)
    return max(pitch, span / MAX_GRID)


def register_pair(fixed: CalibratedChannel, moving: CalibratedChannel, kind: str = "height", *,
                  moving_kind: str | None = None, pair_id: str = "", pitch_um: float | None = None,
                  search_um: float | None = None, highpass_um: float = 4.0, smooth_um: float = 0.0,
                  min_overlap: float = 0.3, moving_width_um: float | None = None,
                  moving_origin_um: tuple[float, float] | None = None, note: str = "") -> RegistrationResult:
    """Register ``moving`` onto ``fixed``; see module docstring."""
    pitch = choose_pitch(fixed, moving, pitch_um)
    if moving_width_um is not None:
        scale = moving_width_um / moving.width_um
        moving = moving.model_copy(update={
            "um_per_px_x": moving.um_per_px_x * scale, "um_per_px_y": moving.um_per_px_y * scale,
            "x_end_um": moving.x_start_um + moving.width_um * scale,
            "y_end_um": moving.y_start_um + moving.height_um * scale})
    F_raw = resample_to_pitch(fixed, pitch)
    M_raw = resample_to_pitch(moving, pitch)
    F, Fm = representation(F_raw, kind, pitch, highpass_um, smooth_um)
    M, Mm = representation(M_raw, moving_kind or kind, pitch, highpass_um, smooth_um)

    mx0, my0 = moving_origin_um if moving_origin_um else (moving.x_start_um, moving.y_start_um)
    prior = ((my0 - fixed.y_start_um) / pitch, (mx0 - fixed.x_start_um) / pitch)

    ncc, overlap, off = masked_ncc(F, Fm, M, Mm, min_overlap)
    pi, pj = int(round(prior[0])) + off[0], int(round(prior[1])) + off[1]
    if 0 <= pi < ncc.shape[0] and 0 <= pj < ncc.shape[1]:
        ncc_prior = float(ncc[pi, pj])
    else:
        ncc_prior = float("nan")
    search = ncc.copy()
    if search_um is not None:
        r = int(np.ceil(search_um / pitch))
        window = np.zeros_like(search, dtype=bool)
        window[max(pi - r, 0):pi + r + 1, max(pj - r, 0):pj + r + 1] = True
        search[~window] = -1
    bi, bj = np.unravel_index(int(np.argmax(search)), search.shape)
    top, left = int(bi - off[0]), int(bj - off[1])
    ncc_best = float(search[bi, bj])

    crops = _overlap_crops(F, Fm, M, Mm, top, left)
    status = "registered"
    sub = (0.0, 0.0)
    ecc_cc = None
    gap_nm = 0.0
    blocks: list[tuple[float, float]] = []
    if crops is not None:
        fa, fam, mb, mbm = crops
        joint = fam & mbm
        ecc = ecc_translation(fa, mb, joint)
        pcc = pcc_translation(fa, mb)
        if ecc is not None and abs(ecc[0]) < 3 and abs(ecc[1]) < 3:
            sub = (ecc[0], ecc[1])
            ecc_cc = ecc[2]
            gap_nm = 1000 * pitch * float(np.hypot(ecc[0] - pcc[0], ecc[1] - pcc[1]))
        elif abs(pcc[0]) < 3 and abs(pcc[1]) < 3:
            sub = pcc
            status = "registered_pcc_only"
        blocks = _half_block_estimates(fa, mb, joint)
    found = (top + sub[0], left + sub[1])
    overlap_frac = float(overlap[bi, bj] / max(Mm.sum(), 1))

    if len(blocks) >= 2:
        arr = np.array(blocks)
        se = arr.std(axis=0, ddof=1) / np.sqrt(len(arr) / 2)
    else:
        se = np.array([0.5, 0.5])
        status = "low_confidence" if status == "registered" else status
    sigma_px = np.sqrt(se ** 2 + (gap_nm / 1000 / pitch / 2) ** 2 + (1 / 20) ** 2 / 12)
    sigma_nm = (float(1000 * pitch * sigma_px[1]), float(1000 * pitch * sigma_px[0]))

    if ncc_best < 0.2:
        status = "low_confidence"
    offset_um = ((found[1] - prior[1]) * pitch, (found[0] - prior[0]) * pitch)
    return RegistrationResult(
        pair_id=pair_id or f"{fixed.name}<-{moving.name}", sample=fixed.sample,
        fixed_id=fixed.channel_id, moving_id=moving.channel_id, representation=kind if not moving_kind else f"{kind}/{moving_kind}",
        pitch_um=pitch, prior_top_left_px=prior, found_top_left_px=found,
        stage_offset_um=(float(offset_um[0]), float(offset_um[1])), sigma_nm=sigma_nm,
        ncc_at_prior=ncc_prior, ncc_registered=ncc_best, overlap_fraction=overlap_frac,
        ecc_cc=ecc_cc, method_gap_nm=gap_nm, block_shifts_px=blocks, status=status, note=note,
    )


def map_moving_pixel(result: RegistrationResult, fixed: CalibratedChannel, moving: CalibratedChannel,
                     moving_rc: tuple[float, float], moving_width_um: float | None = None) -> tuple[float, float]:
    """Fixed-grid (row, col) of a moving-channel pixel under the registration result."""
    scale = (moving_width_um / moving.width_um) if moving_width_um else 1.0
    y_um = moving_rc[0] * moving.um_per_px_y * scale + result.found_top_left_px[0] * result.pitch_um
    x_um = moving_rc[1] * moving.um_per_px_x * scale + result.found_top_left_px[1] * result.pitch_um
    return y_um / fixed.um_per_px_y, x_um / fixed.um_per_px_x


def warp_to_fixed(result: RegistrationResult, fixed: CalibratedChannel, moving: CalibratedChannel,
                  arr: np.ndarray | None = None, moving_width_um: float | None = None, order: int = 1) -> np.ndarray:
    """Resample a moving channel onto the fixed channel's native grid (NaN outside)."""
    arr = moving.load() if arr is None else arr
    scale = (moving_width_um / moving.width_um) if moving_width_um else 1.0
    fy, fx = fixed.shape_yx
    rr, cc = np.mgrid[0:fy, 0:fx].astype(np.float64)
    y_um = rr * fixed.um_per_px_y - result.found_top_left_px[0] * result.pitch_um
    x_um = cc * fixed.um_per_px_x - result.found_top_left_px[1] * result.pitch_um
    mr = y_um / (moving.um_per_px_y * scale)
    mc = x_um / (moving.um_per_px_x * scale)
    finite = np.isfinite(arr)
    filled = np.where(finite, arr, 0).astype(np.float32)
    out = ndimage.map_coordinates(filled, [mr, mc], order=order, mode="constant", cval=np.nan)
    inside = (mr >= 0) & (mr <= arr.shape[0] - 1) & (mc >= 0) & (mc <= arr.shape[1] - 1)
    ok = ndimage.map_coordinates(finite.astype(np.float32), [mr, mc], order=1, mode="constant", cval=0) > 0.5
    out[~(inside & ok)] = np.nan
    return out.astype(np.float32)


# --------------------------------------------------------------------------
# Scale audit: which scan width does the image evidence support?

def scale_audit(fixed: CalibratedChannel, moving: CalibratedChannel, widths_um: list[float], kind: str = "height",
                moving_kind: str | None = None, highpass_um: float = 4.0, smooth_um: float = 0.0) -> list[dict]:
    rows = []
    for width in widths_um:
        res = register_pair(fixed, moving, kind, moving_kind=moving_kind, moving_width_um=width,
                            highpass_um=highpass_um, smooth_um=smooth_um, min_overlap=0.5,
                            pair_id=f"scale_audit_{width:g}um")
        rows.append({"fixed_id": fixed.channel_id, "moving_id": moving.channel_id,
                     "hypothesis_width_um": width, "best_ncc": res.ncc_registered,
                     "found_offset_um": res.stage_offset_um})
    return rows


def landmark_centroid_um(ch: CalibratedChannel, dark: bool = True, near_px: tuple[float, float] | None = None,
                         percentile: float = 99.0, sigma: float = 1.0) -> tuple[float, float]:
    """Stage (x, y) in um of the most extreme blob, used as an independent landmark check."""
    from skimage import measure

    x = ch.load()
    x = np.where(np.isfinite(x), x, np.nanmedian(x))
    x = ndimage.gaussian_filter(x, sigma)
    v = -x if dark else x
    lab = measure.label(v > np.percentile(v, percentile))
    props = measure.regionprops(lab)
    if near_px is not None:
        props.sort(key=lambda p: np.hypot(p.centroid[0] - near_px[0], p.centroid[1] - near_px[1]))
    else:
        props.sort(key=lambda p: -p.area)
    r, c = props[0].centroid
    return ch.x_start_um + c * ch.um_per_px_x, ch.y_start_um + r * ch.um_per_px_y


def duplicate_content(a: CalibratedChannel, b: CalibratedChannel) -> float:
    """Pixel-for-pixel correlation of two same-shape channels (1.0 = identical scan)."""
    if tuple(a.shape_yx) != tuple(b.shape_yx):
        return float("nan")
    x, y = a.load(), b.load()
    ok = np.isfinite(x) & np.isfinite(y)
    hx = x - ndimage.gaussian_filter(np.where(ok, x, np.nanmean(x)), 25)
    hy = y - ndimage.gaussian_filter(np.where(ok, y, np.nanmean(y)), 25)
    return float(np.corrcoef(hx[ok], hy[ok])[0, 1])


# --------------------------------------------------------------------------
# The registration plan for the three samples

@dataclass(frozen=True)
class PairSpec:
    pair_id: str
    fixed: tuple[str, str]
    moving: tuple[str, str]
    kind: str
    moving_kind: str | None = None
    highpass_um: float = 4.0
    smooth_um: float = 0.0
    min_overlap: float = 0.3
    search_um: float | None = None
    purpose: str = ""


PAIRS: tuple[PairSpec, ...] = (
    PairSpec("brass_afm_trace_to_sem", ("brass_main", "height_shape_from_shading_processed"),
             ("brass_main", "afm_height_trace_processed"), "height",
             purpose="AFM height onto the SEM/BSD frame via the vendor BSD height (same physical quantity)"),
    PairSpec("brass_afm_retrace_to_sem", ("brass_main", "height_shape_from_shading_processed"),
             ("brass_main", "afm_height_retrace_processed"), "height",
             purpose="same with the retrace scan; trace-retrace difference = AFM lateral hysteresis"),
    PairSpec("brass_afm_trace_to_se", ("brass_main", "sem_secondary_electron"),
             ("brass_main", "afm_height_trace_processed"), "gradient",
             purpose="independent cross-check on SE only (base workflow without BSD)"),
    PairSpec("brass_vendor_aligned_afm_check", ("brass_main", "height_shape_from_shading_processed"),
             ("brass_main", "afm_height_trace_processed_feature_aligned_to_sem"), "height", search_um=4, min_overlap=0.2,
             purpose="residual error of the vendor's feature-anchored AFM-to-SEM product"),
    PairSpec("brass_eds_cu_to_sem", ("brass_main", "composition_processed"),
             ("brass_main", "eds_Cu_element_map"), "intensity", highpass_um=3, smooth_um=0.3, min_overlap=0.8, search_um=6,
             purpose="EDS map onto the SEM frame; limited by the 0.45 um EDS pixel"),
    PairSpec("polymer_afm_to_sem", ("polymer_fine", "bsd_height_shape_from_shading"),
             ("polymer_fine", "afm_topography_trace_processed"), "height", highpass_um=2,
             purpose="22 um AFM onto the 40 um SEM/BSD frame"),
    PairSpec("polymer_se_to_bsd", ("polymer_fine", "bsd_ne"), ("polymer_fine", "sem_se_7p5kV"), "gradient", search_um=3,
             purpose="drift between the SE and BSD acquisitions of the same 40 um region"),
    PairSpec("polymer_se15kv_to_se7p5kv", ("polymer_fine", "sem_se_7p5kV"), ("polymer_fine", "sem_se_15kV"), "intensity",
             highpass_um=2, smooth_um=0.2, search_um=3,
             purpose="repeat SE at 15 kV; very weak surface contrast, expected to be low confidence"),
    PairSpec("polymer_broad_afm_to_bsd", ("polymer_broad", "bsd_height_broad"), ("polymer_broad", "afm_topography_trace"),
             "height", highpass_um=8, purpose="broad-area 22 um AFM onto the 34 um BSD height"),
    PairSpec("wire_afm20_to_eds_nb", ("wire_60um", "eds_Nb_60um_1000px"), ("wire_60um", "afm_topography_retrace_20um_500px"),
             "intensity", moving_kind="height", highpass_um=8, smooth_um=0.3,
             purpose="nested 20 um AFM onto the 60 um Nb map (Nb bundles stand proud after polishing)"),
    PairSpec("wire_afm20_to_se60", ("wire_60um", "se_60um_4000px"), ("wire_60um", "afm_topography_retrace_20um_500px"),
             "intensity", moving_kind="height", highpass_um=8, smooth_um=0.3,
             purpose="nested 20 um AFM onto the 60 um SE image"),
    PairSpec("wire_eds_nb_to_se60", ("wire_60um", "se_60um_4000px"), ("wire_60um", "eds_Nb_60um_1000px"),
             "intensity", highpass_um=8, smooth_um=0.3, min_overlap=0.5,
             purpose="EDS-to-SE drift; closes the AFM/SE/EDS triangle"),
    PairSpec("wire_supp_440_to_600_survey", ("wire_supp_440um", "r07_sem_se"), ("wire_supp_440um", "r05_sem_se"),
             "intensity", highpass_um=20, purpose="Dec 15 supplement: 440 um EDS-matched SE inside the 600 um survey"),
    PairSpec("wire_supp_440_offset_frame", ("wire_supp_440um", "r04_sem_se"), ("wire_supp_440um", "r05_sem_se"),
             "intensity", highpass_um=20, purpose="Dec 15 supplement: the 'slightly offset' r04 frame"),
    PairSpec("wire_supp_200_short_field", ("wire_supp_200um", "r01_sem_se"), ("wire_supp_200um", "r02_sem_se"),
             "intensity", highpass_um=10, purpose="Dec 15 supplement: 200 x 89 um field inside the 200 um field"),
)

TRACE_RETRACE = (
    ("brass_main", "afm_height_trace_processed", "afm_height_retrace_processed"),
    ("brass_main", "afm_height_trace_acquired", "afm_height_retrace_acquired"),
    ("polymer_fine", "afm_topography_trace_processed", "afm_topography_retrace_processed"),
    ("polymer_fine", "fire_topography_trace_processed", "fire_topography_retrace_processed"),
    ("polymer_broad", "afm_topography_trace", "afm_topography_retrace"),
)

REGISTRABLE_NCC = 0.2


def run_pair(spec: PairSpec, catalog: list[CalibratedChannel]) -> RegistrationResult:
    fixed = ingest.find(catalog, *spec.fixed)
    moving = ingest.find(catalog, *spec.moving)
    return register_pair(fixed, moving, spec.kind, moving_kind=spec.moving_kind, pair_id=spec.pair_id,
                         highpass_um=spec.highpass_um, smooth_um=spec.smooth_um, min_overlap=spec.min_overlap,
                         search_um=spec.search_um, note=spec.purpose)


def trace_retrace_offset(catalog: list[CalibratedChannel], scene: str, trace: str, retrace: str) -> dict:
    """Lateral (x, y) offset of the retrace image relative to trace, in nm, sub-pixel."""
    t = ingest.find(catalog, scene, trace)
    r = ingest.find(catalog, scene, retrace)
    res = register_pair(t, r, "height", highpass_um=2.0, search_um=1.0, min_overlap=0.8,
                        pair_id=f"{scene}:{trace}->{retrace}")
    return {"scene": scene, "trace": trace, "retrace": retrace,
            "dx_nm": 1000 * res.stage_offset_um[0], "dy_nm": 1000 * res.stage_offset_um[1],
            "sigma_x_nm": res.sigma_nm[0], "sigma_y_nm": res.sigma_nm[1], "ncc": res.ncc_registered,
            "pixel_nm": 1000 * t.um_per_px_x}


def landmark_checks(catalog: list[CalibratedChannel], results: dict[str, RegistrationResult]) -> list[dict]:
    """Compare registration offsets with an independent inclusion-centroid measurement (Brass)."""
    f = lambda n: ingest.find(catalog, "brass_main", n)
    sem_pts = [landmark_centroid_um(f(n)) for n in ("composition_processed", "sem_secondary_electron",
                                                    "height_shape_from_shading_processed")]
    sem_xy = np.mean(sem_pts, axis=0)
    sem_spread = float(np.max(np.linalg.norm(np.array(sem_pts) - sem_xy, axis=1)))
    rows = []
    for pair_id, name, near in (("brass_afm_trace_to_sem", "afm_height_trace_processed", None),
                                ("brass_eds_cu_to_sem", "eds_Cu_element_map", (23, 38))):
        xy = landmark_centroid_um(f(name), near_px=near)
        needed = (sem_xy[0] - xy[0], sem_xy[1] - xy[1])
        reg = results[pair_id].stage_offset_um
        rows.append({"pair_id": pair_id, "landmark": "elongated inclusion centroid",
                     "landmark_offset_dx_um": needed[0], "landmark_offset_dy_um": needed[1],
                     "registered_dx_um": reg[0], "registered_dy_um": reg[1],
                     "disagreement_um": float(np.hypot(needed[0] - reg[0], needed[1] - reg[1])),
                     "sem_centroid_spread_um": sem_spread})
    return rows


def closure_checks(results: dict[str, RegistrationResult]) -> list[dict]:
    a = np.array(results["wire_afm20_to_eds_nb"].stage_offset_um)
    b = np.array(results["wire_afm20_to_se60"].stage_offset_um)
    c = np.array(results["wire_eds_nb_to_se60"].stage_offset_um)
    loop = (a - b) + c
    sig = np.sqrt(sum(results[k].sigma_total_nm ** 2 for k in
                      ("wire_afm20_to_eds_nb", "wire_afm20_to_se60", "wire_eds_nb_to_se60")))
    out = [{"loop": "wire AFM20 -> EDS Nb -> SE60 -> AFM20", "closure_dx_nm": 1000 * loop[0],
            "closure_dy_nm": 1000 * loop[1], "closure_nm": 1000 * float(np.hypot(*loop)),
            "combined_sigma_nm": float(sig)}]
    d = np.array(results["brass_afm_trace_to_sem"].stage_offset_um) - np.array(results["brass_afm_trace_to_se"].stage_offset_um)
    out.append({"loop": "brass AFM -> BSD height vs AFM -> SE (shared SEM frame)", "closure_dx_nm": 1000 * d[0],
                "closure_dy_nm": 1000 * d[1], "closure_nm": 1000 * float(np.hypot(*d)),
                "combined_sigma_nm": float(np.hypot(results["brass_afm_trace_to_sem"].sigma_total_nm,
                                                    results["brass_afm_trace_to_se"].sigma_total_nm))})
    return out


def wire_afm_scale_audit(catalog: list[CalibratedChannel]) -> dict:
    """Decide which scan width the Wire AFM topography really has."""
    f = lambda n: ingest.find(catalog, "wire_60um", n)
    a20, a60 = f("afm_topography_retrace_20um_500px"), f("afm_topography_retrace_60um_500px")
    dup = duplicate_content(a20, a60)
    rows = scale_audit(f("eds_Nb_60um_1000px"), a60, [20.0, 30.0, 40.0, 60.0], kind="intensity",
                       moving_kind="height", highpass_um=8, smooth_um=0.3)
    best = max(rows, key=lambda r: r["best_ncc"])
    nominal = next(r for r in rows if r["hypothesis_width_um"] == 60.0)
    return {"duplicate_ncc_20um_vs_60um_export": dup, "audit": rows,
            "supported_width_um": best["hypothesis_width_um"], "supported_ncc": best["best_ncc"],
            "nominal_60um_ncc": nominal["best_ncc"],
            "mislabeled_channel": a60.channel_id if best["hypothesis_width_um"] != 60.0 and dup > 0.9 else None}


def run_all(catalog: list[CalibratedChannel] | None = None, out_dir=None) -> dict:
    import pandas as pd
    from pathlib import Path

    catalog = catalog if catalog is not None else ingest.load_catalog()
    results = {spec.pair_id: run_pair(spec, catalog) for spec in PAIRS}
    for res in results.values():
        if res.ncc_registered < REGISTRABLE_NCC:
            res.status = "not_registrable"
    tr = [trace_retrace_offset(catalog, *row) for row in TRACE_RETRACE]
    out = {
        "pairs": results,
        "trace_retrace": tr,
        "landmarks": landmark_checks(catalog, results),
        "closure": closure_checks(results),
        "wire_scale": wire_afm_scale_audit(catalog),
    }
    if out_dir is not None:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([r.row() for r in results.values()]).to_csv(out_dir / "registration_pairs.csv", index=False)
        pd.DataFrame(tr).to_csv(out_dir / "trace_retrace_lateral_offset.csv", index=False)
        pd.DataFrame(out["landmarks"]).to_csv(out_dir / "landmark_check.csv", index=False)
        pd.DataFrame(out["closure"]).to_csv(out_dir / "closure_check.csv", index=False)
        ws = out["wire_scale"]
        pd.DataFrame([{**r, "found_offset_um": str(tuple(round(v, 3) for v in r["found_offset_um"]))} for r in ws["audit"]]
                     ).assign(duplicate_ncc_20um_vs_60um_export=ws["duplicate_ncc_20um_vs_60um_export"],
                              mislabeled_channel=ws["mislabeled_channel"]).to_csv(out_dir / "wire_afm_scale_audit.csv", index=False)
    return out


def load_results(out_dir=None):
    """Read cached registration tables written by ``run_all``."""
    import pandas as pd
    from pathlib import Path

    out_dir = Path(out_dir or ingest.REPO / "outputs" / "registration")
    return {name: pd.read_csv(out_dir / f"{name}.csv") for name in
            ("registration_pairs", "trace_retrace_lateral_offset", "landmark_check", "closure_check", "wire_afm_scale_audit")
            if (out_dir / f"{name}.csv").exists()}


if __name__ == "__main__":
    import pandas as pd

    pd.set_option("display.width", 200)
    res = run_all(out_dir=ingest.REPO / "outputs" / "registration")
    cols = ["pair_id", "status", "stage_offset_dx_um", "stage_offset_dy_um", "sigma_total_nm", "ncc_registered"]
    print(pd.DataFrame([r.row() for r in res["pairs"].values()])[cols].round(3).to_string(index=False))
    print(pd.DataFrame(res["trace_retrace"]).round(2).to_string(index=False))
    print(pd.DataFrame(res["landmarks"]).round(3).to_string(index=False))
    print(pd.DataFrame(res["closure"]).round(1).to_string(index=False))
    ws = res["wire_scale"]
    print({k: v for k, v in ws.items() if k != "audit"})
