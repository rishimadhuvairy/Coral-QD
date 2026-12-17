"""EDS-supported material classification with per-pixel confidence.

Inputs per field:

* Brass and Polymer ship full 90 x 90 x 2048 spectral cubes. Coral-QD integrates
  net characteristic-line counts (peak window minus linear side-window background).
* Wire fields ship stored element maps only (no cube), so the maps are used.

Pixels are 3 x 3 binned (cubes) or Gaussian-smoothed (maps) to beat Poisson noise,
turned into compositional fractions, standardized, and clustered with a Gaussian
mixture. The number of classes (1-5) is chosen by BIC; a split is only accepted as
"EDS-supported" when BIC improves clearly over one class and the classes are
spatially coherent. Each class is named from a short per-sample list of candidate
materials by which elements are enriched relative to the field mean.

Everything is relative. Class names say "consistent with", and the reported
line ratios are net-count ratios.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage
from sklearn.mixture import GaussianMixture

from src import ingest

LINES_KEV = {
    "C": 0.277, "N": 0.392, "O": 0.525, "Cu_L": 0.930, "Zn_L": 1.012, "Al": 1.487, "Si": 1.740,
    "S": 2.307, "Pb_M": 2.345, "Sn": 3.444, "Fe": 6.400, "Ni": 7.478, "Cu": 8.046, "Zn": 8.639,
}
BIC_MIN_GAIN = 0.02
COHERENCE_MIN = 0.6
MAX_K = 5


@dataclass
class Candidate:
    name: str
    enriched: tuple[str, ...]
    depleted: tuple[str, ...] = ()
    low_total: bool = False


CANDIDATES = {
    "Brass": [
        Candidate("Cu-rich brass phase (consistent with alpha brass)", ("Cu",), ("Zn",)),
        Candidate("Zn-rich brass phase (consistent with beta-prime brass)", ("Zn",), ("Cu",)),
        Candidate("Inclusion: low Cu and Zn signal (non-brass particle or pit)", (), (), low_total=True),
    ],
    "Wire": [
        Candidate("Nb3Sn filament (Nb and Sn enriched)", ("Nb", "Sn")),
        Candidate("Nb-rich filament core", ("Nb",)),
        Candidate("Cu matrix / stabilizer", ("Cu",)),
        Candidate("Ta diffusion barrier (Ta; overlaps Si K at 1.74 keV)", ("Ta",)),
        Candidate("Sn-rich region", ("Sn",)),
        Candidate("Mounting resin (C, O)", ("C", "O")),
        Candidate("Polishing residue / filler (Al, Si)", ("Al", "Si")),
        Candidate("Ti-bearing region", ("Ti",)),
        Candidate("N-rich region", ("N",)),
    ],
    "Polymer": [
        Candidate("Thin film over Si substrate (Si enriched)", ("Si",)),
        Candidate("Thicker hydrocarbon film (C enriched)", ("C",)),
    ],
}


@dataclass
class EdsField:
    field_id: str
    sample: str
    source: str
    elements: list[str]
    features: np.ndarray
    total_counts: np.ndarray
    pitch_um: float
    extent_um: tuple[float, float, float, float]
    shape: tuple[int, int]
    notes: list[str] = field(default_factory=list)


@dataclass
class EdsResult:
    field_id: str
    sample: str
    k: int
    supported: bool
    labels: np.ndarray
    posterior_max: np.ndarray
    entropy: np.ndarray
    classes: list[dict]
    bic: dict
    coherence: float
    pitch_um: float
    extent_um: tuple[float, float, float, float]
    elements: list[str]
    notes: list[str]


# --------------------------------------------------------------------------
# Feature extraction

def _window(E: np.ndarray, center: float, half: float) -> np.ndarray:
    return (E > center - half) & (E < center + half)


def net_line_counts(cube: np.ndarray, E_keV: np.ndarray, center: float, half: float = 0.07) -> np.ndarray:
    peak = _window(E_keV, center, half)
    side = _window(E_keV, center - 2.5 * half, half / 2) | _window(E_keV, center + 2.5 * half, half / 2)
    bg = cube[..., side].mean(axis=-1) * peak.sum()
    return cube[..., peak].sum(axis=-1) - bg


def _bin(a: np.ndarray, k: int) -> np.ndarray:
    ny, nx = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    return a[:ny, :nx].reshape(ny // k, k, nx // k, k, *a.shape[2:]).sum(axis=(1, 3))


def cube_field(sample: str, field_id: str, cube_path, energy_path, elements: list[str], extent_um, bin_px: int = 3) -> EdsField:
    cube = np.load(cube_path)
    E = np.load(energy_path) / 1000.0
    cube = _bin(cube, bin_px)
    nets = np.stack([np.maximum(net_line_counts(cube, E, LINES_KEV[e]), 0) for e in elements], axis=-1)
    total = cube.sum(axis=-1)
    x0, x1, y0, y1 = extent_um
    pitch = (x1 - x0) / cube.shape[1]
    return EdsField(field_id, sample, f"spectral cube, {bin_px}x{bin_px} binned", elements, nets, total, pitch,
                    extent_um, nets.shape[:2])


def map_field(sample: str, field_id: str, channels: list, smooth_px: float = 1.5) -> EdsField:
    maps, elements = [], []
    for ch in channels:
        a = ch.load().astype(np.float64)
        a = np.where(np.isfinite(a), a, 0.0)
        a = ndimage.gaussian_filter(a, smooth_px)
        scale = np.percentile(a, 99.5)
        maps.append(a / scale if scale > 0 else a)
        elements.append(ch.element)
    stack = np.stack(maps, axis=-1)
    ref = channels[0]
    notes = []
    if any(getattr(ch, "_partial", False) for ch in channels):
        notes.append("partial frame")
    return EdsField(field_id, sample, "stored element maps (no spectral cube)", elements, stack,
                    stack.sum(axis=-1), ref.um_per_px_x, ref.extent_um(), stack.shape[:2], notes)


def eds_fields(catalog=None) -> list[EdsField]:
    catalog = catalog if catalog is not None else ingest.load_catalog()
    brass = ingest.package_dir("FusionScope_Hackathon_Brass_Dataset_20261202") / "data/Brass/EDS"
    poly = ingest.package_dir("FusionScope_Hackathon_Polymer_Dataset_20261202") / "data/Polymer/fine_area/EDS"
    cu = ingest.find(catalog, "brass_main", "eds_Cu_element_map")
    si = ingest.find(catalog, "polymer_fine", "element_map_Z14_Si")
    fields = [
        cube_field("Brass", "brass_eds_40um", brass / "eds_spectral_cube_counts.npy", brass / "eds_spectral_energy_eV.npy",
                   ["Cu", "Zn"], cu.extent_um()),
        cube_field("Polymer", "polymer_eds_40um", poly / "eds_spectral_cube_counts.npy", poly / "eds_spectral_energy_eV.npy",
                   ["C", "Si"], si.extent_um()),
    ]
    groups = {
        "wire_eds_60um": ("wire_60um", "_60um_1000px"),
        "wire_eds_700um": ("wire_700um", "_700um_1000px"),
        "wire_supp_eds_200um": ("wire_supp_200um", "r03_eds_"),
        "wire_supp_eds_440um": ("wire_supp_440um", "r06_eds_"),
    }
    for field_id, (scene, token) in groups.items():
        chans = [c for c in catalog if c.scene == scene and c.modality == "EDS_MAP" and token in c.name]
        chans.sort(key=lambda c: c.atomic_number or 0)
        f = map_field("Wire", field_id, chans)
        if field_id == "wire_supp_eds_200um":
            f.notes.append("frame saved with actual_num_lines=10 of 400; treated as a snapshot")
        if field_id == "wire_eds_700um":
            f.notes.append("pixels are 0.70 x 0.68 um: single filaments are not resolved")
        fields.append(f)
    return fields


# --------------------------------------------------------------------------
# Classification

def _fractions(f: EdsField) -> np.ndarray:
    X = f.features.reshape(-1, f.features.shape[-1]).astype(np.float64)
    s = X.sum(axis=1, keepdims=True)
    frac = np.divide(X, s, out=np.zeros_like(X), where=s > 0)
    tot = f.total_counts.reshape(-1, 1).astype(np.float64)
    tot = np.log1p(np.maximum(tot, 0))
    return np.hstack([frac, (tot - tot.mean()) / (tot.std() + 1e-12)])


def _coherence(labels: np.ndarray) -> float:
    same = []
    for dy, dx in ((0, 1), (1, 0)):
        a = labels[: labels.shape[0] - dy, : labels.shape[1] - dx]
        b = labels[dy:, dx:]
        same.append((a == b).mean())
    return float(np.mean(same))


def _name_class(sample: str, enrich: dict[str, float], total_z: float, dominant: str,
                mean_frac: dict[str, float] | None = None) -> str:
    """Name a class from the sample's candidate list.

    A candidate scores the sum of its element enrichments, and a candidate whose
    every listed element is actually enriched beats a single-element match.
    """
    best, best_score = None, 0.0
    for cand in CANDIDATES.get(sample, []):
        if cand.low_total:
            score = -total_z if total_z < -1.5 else 0.0
        else:
            if any(e not in enrich for e in cand.enriched):
                continue
            vals = [enrich[e] for e in cand.enriched]
            if min(vals) <= 0.25:
                continue
            score = sum(vals) + 0.5 * len(vals)
            for e in cand.depleted:
                if e in enrich and enrich[e] > 0:
                    score = 0.0
        if score > best_score:
            best, best_score = cand.name, score
    if (best is None or best_score < 0.5) and mean_frac and mean_frac.get(dominant, 0) > 0.8:
        for cand in CANDIDATES.get(sample, []):
            if cand.enriched == (dominant,):
                return cand.name
    if sample == "Polymer" and dominant == "Si" and (best is None or best_score < 0.5):
        for cand in CANDIDATES.get("Polymer", []):
            if cand.enriched == ("Si",):
                return cand.name
    if best is None or best_score < 0.5:
        return f"{dominant}-dominated region (no listed material fits more closely)"
    return best


def classify(f: EdsField, seed: int = 0) -> EdsResult:
    X = _fractions(f)
    keep = np.isfinite(X).all(axis=1)
    mu, sd = X[keep].mean(axis=0), X[keep].std(axis=0) + 1e-12
    Z = (X - mu) / sd
    rng = np.random.default_rng(seed)
    fit_idx = np.where(keep)[0]
    if fit_idx.size > 20000:
        fit_idx = rng.choice(fit_idx, 20000, replace=False)
    bic, models = {}, {}
    for k in range(1, MAX_K + 1):
        gm = GaussianMixture(k, covariance_type="full", random_state=seed, n_init=3, reg_covar=1e-4)
        gm.fit(Z[fit_idx])
        bic[k] = float(gm.bic(Z[fit_idx]))
        models[k] = gm
    k_best = min(bic, key=bic.get)
    while k_best > 1:
        frac = np.bincount(models[k_best].predict(Z[keep]), minlength=k_best) / keep.sum()
        if frac.min() >= 0.005:
            break
        k_best -= 1
    gain = (bic[1] - bic[k_best]) / abs(bic[1]) if k_best > 1 else 0.0
    gm = models[k_best]
    post = gm.predict_proba(Z)
    labels = post.argmax(axis=1).reshape(f.shape)
    pmax = post.max(axis=1).reshape(f.shape)
    ent = (-(post * np.log(np.clip(post, 1e-12, 1))).sum(axis=1) / np.log(max(k_best, 2))).reshape(f.shape)
    coh = _coherence(labels) if k_best > 1 else 1.0
    supported = k_best > 1 and gain >= BIC_MIN_GAIN and coh >= COHERENCE_MIN

    frac_cols = X[:, : len(f.elements)]
    classes = []
    order = np.argsort([-(labels == c).sum() for c in range(k_best)])
    lab_flat = labels.ravel()
    tot_z_all = Z[:, -1]
    for c in order:
        m = lab_flat == c
        enrich, mean_frac = {}, {}
        for j, e in enumerate(f.elements):
            col = frac_cols[:, j]
            key = e.replace("_L", "").replace("_M", "")
            enrich[key] = float((col[m].mean() - col.mean()) / (col.std() + 1e-12))
            mean_frac[key] = float(col[m].mean())
        tz = float(tot_z_all[m].mean())
        dominant = max(mean_frac, key=mean_frac.get)
        name = _name_class(f.sample, enrich, tz, dominant, mean_frac) if supported \
            else "Single EDS class (no material split supported)"
        row = {"field_id": f.field_id, "class": int(c), "material": name, "pixel_fraction": float(m.mean()),
               "area_um2": float(m.sum() * f.pitch_um ** 2), "mean_posterior": float(post[m, c].mean()),
               "total_counts_z": tz}
        row.update({f"enrich_z_{k}": v for k, v in enrich.items()})
        if {"Cu", "Zn"} <= set(f.elements):
            cu, zn = f.features.reshape(-1, len(f.elements))[:, f.elements.index("Cu")], \
                f.features.reshape(-1, len(f.elements))[:, f.elements.index("Zn")]
            row["net_ratio_Cu_over_CuZn"] = float(cu[m].sum() / max(cu[m].sum() + zn[m].sum(), 1))
        classes.append(row)
    notes = list(f.notes)
    if not supported:
        why = []
        if k_best == 1:
            why.append("BIC prefers one class")
        elif gain < BIC_MIN_GAIN:
            why.append(f"BIC gain {gain:.3f} below {BIC_MIN_GAIN}")
        if coh < COHERENCE_MIN:
            why.append(f"spatial coherence {coh:.2f} below {COHERENCE_MIN}")
        notes.append("EDS does not support a material split: " + "; ".join(why))
    return EdsResult(f.field_id, f.sample, k_best, supported, labels, pmax, ent, classes,
                     {**bic, "relative_gain": gain}, coh, f.pitch_um, f.extent_um, f.elements, notes)


def polymer_si_vs_domains(result_field: EdsField, catalog=None) -> float:
    """Correlation between the Si substrate signal and the BSD domain contrast (90 px grid)."""
    from skimage.transform import resize

    catalog = catalog if catalog is not None else ingest.load_catalog()
    comp = ingest.find(catalog, "polymer_fine", "bsd_composition").load()
    comp = np.where(np.isfinite(comp), comp, np.nanmedian(comp))
    si = result_field.features[..., result_field.elements.index("Si")]
    c = resize(comp, si.shape, anti_aliasing=True)
    return float(np.corrcoef(si.ravel(), c.ravel())[0, 1])


def run_all(catalog=None, out_dir=None) -> dict:
    import pandas as pd
    from pathlib import Path

    catalog = catalog if catalog is not None else ingest.load_catalog()
    fields = eds_fields(catalog)
    results = {f.field_id: classify(f) for f in fields}
    brass = results["brass_eds_40um"]
    tot = next(f for f in fields if f.field_id == "brass_eds_40um").total_counts
    n_low = int((tot <= np.percentile(tot, 2)).sum())
    brass.notes.append(
        f"{n_low} binned pixels ({n_low * brass.pitch_um ** 2:.1f} um2) are in the lowest 2% of Cu+Zn counts. "
        "That low-count mask is wider than the named inclusion class.")
    poly_field = next(f for f in fields if f.field_id == "polymer_eds_40um")
    corr = polymer_si_vs_domains(poly_field, catalog)
    results["polymer_eds_40um"].notes.append(
        f"Si substrate signal against BSD domain contrast: r = {corr:.2f}. "
        "PS and LDPE are both hydrocarbons on a silicon wafer. "
        "The silicon EDS signal stays a substrate measurement.")
    summary = []
    for res in results.values():
        summary.append({"field_id": res.field_id, "sample": res.sample, "classes": res.k,
                        "eds_supported_split": res.supported, "bic_relative_gain": res.bic["relative_gain"],
                        "spatial_coherence": res.coherence, "median_posterior": float(np.median(res.posterior_max)),
                        "pixel_um": res.pitch_um, "elements": ",".join(res.elements), "notes": " | ".join(res.notes)})
    if out_dir is not None:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(summary).round(4).to_csv(out_dir / "eds_classification_summary.csv", index=False)
        pd.DataFrame([c for r in results.values() for c in r.classes]).round(4).to_csv(
            out_dir / "eds_classes.csv", index=False)
    return {"results": results, "fields": {f.field_id: f for f in fields}, "summary": summary,
            "polymer_si_domain_r": corr}


if __name__ == "__main__":
    import pandas as pd

    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 70)
    out = run_all(out_dir=ingest.REPO / "outputs" / "eds")
    print(pd.DataFrame(out["summary"]).drop(columns=["notes"]).round(3).to_string(index=False))
    rows = [c for r in out["results"].values() for c in r.classes]
    cols = ["field_id", "material", "pixel_fraction", "mean_posterior", "total_counts_z", "net_ratio_Cu_over_CuZn"]
    print(pd.DataFrame(rows)[[c for c in cols if c in pd.DataFrame(rows)]].round(3).to_string(index=False))
    for r in out["results"].values():
        for n in r.notes:
            print(r.field_id, ":", n)
