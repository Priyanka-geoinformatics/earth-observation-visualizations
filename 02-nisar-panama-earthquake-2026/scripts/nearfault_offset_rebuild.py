#!/usr/bin/env python3
"""Rebuild the near-fault coseismic LOS field from PIXEL OFFSETS (the near-fault truth).

Why: the L2 provisional unwrapped phase is spatially corrupt in the near-fault blocks
(north block collapses to a flat plateau, SW lobe wrong sign) because the near-fault LOS
gradient exceeds the unwrapper's fringe-rate limit - the diagnosis in
`northblock_diagnosis.json` / `fig_northblock_arbiter.png`. The integer-fringe DC bridge
is ~right but cannot repair a within-block gradient. The slant-range PIXEL OFFSETS carry
the true near-fault displacement WITHOUT phase unwrapping, and they match the independent
Okada model near-fault; the PHASE is still the better observable in the far/intermediate
field (low noise), where the offsets are noise-dominated.

Construction (all LOS = toward-satellite +, cm, referenced to the far-field point R):
  O   = slant-range offset LOS (raw, const-referenced, SNR-masked, smoothed, regridded)
        -> correct near-fault gradient; noisy where the signal is small (far field).
  P   = bridged phase LOS, ref R (fix_unwrapping) -> correct far/intermediate field.
  Calibrate O onto P's datum by a constant fit in an overlap ring where BOTH are valid
  (phase reliable AND offsets still have signal), then merge:
      H = O_cal            for dist <= R_NEAR        (offsets)
        = P                for dist >= R_FAR         (phase)
        = linear blend     in between.
  Absolute tie: + Okada offset at R (from okada_tie.json), identical to the phase product.

Validation: H and O_cal vs the Okada model LOS (ref R), near / mid / far correlations, and
the across-fault LOS step (comp3 N minus comp4 S, near-fault) - the headline corrected number.

Outputs:
  data/coseismic_nearfault_offset.npz   offset LOS (ref R) + absolute
  data/coseismic_hybrid_field.npz       merged offset(near)+phase(far) LOS, ref R + absolute
  data/nearfault_rebuild_stats.json     calibration, validation, across-fault step
  figures/fig_nearfault_offset_rebuild.png   phase | offset | hybrid | Okada (+ step)
"""
import os, sys, glob, json
import numpy as np, h5py
from scipy.ndimage import uniform_filter, map_coordinates

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fix_unwrapping as F
import okada_tie as OK
from pyproj import Transformer

ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
FR = F.WL / 2 * 100.0                 # cm per fringe (12.195)
# merge radii set from the data: phase is anti-correlated with the offset truth (corrupt)
# out to ~20 km and only becomes reliable (corr>0.9 vs offsets) at ~26 km; offsets go
# noise-dominated past ~30 km. So: offsets <=20 km, phase >=26 km, linear blend between.
R_NEAR, R_FAR = 20.0, 26.0
RING = (26.0, 36.0)                   # overlap ring for O->P datum calibration (phase reliable, offset has signal)


def raw_offset_los(Xt, Yt):
    """Slant-range offset -> LOS (toward-sat +, cm). RAW: only a constant removed (NO plane
    detrend, to preserve the real coseismic gradient), SNR-masked, nan-aware smoothed,
    regridded to the GUNW grid."""
    gf = sorted(glob.glob(F.GOFF))[0]
    f = h5py.File(gf, "r"); b = "science/LSAR/GOFF/grids/frequencyA/pixelOffsets/HH/layer1/"
    rng = f[b + "slantRangeOffset"][:].astype("float32"); snr = f[b + "snr"][:].astype("float32")
    xo = f[b + "xCoordinates"][:].astype("float64"); yo = f[b + "yCoordinates"][:].astype("float64")
    f.close()
    m = (snr > 25) & np.isfinite(rng)
    res = (rng - np.nanmedian(rng[m])) * 100.0
    res = np.clip(res, -700, 700)
    k = max(3, int(round(480.0 / abs(xo[1] - xo[0]))) | 1)
    num = uniform_filter(np.where(m, res, 0.0), size=k)
    den = uniform_filter(m.astype("float32"), size=k)
    off = np.where(den > 0.25, num / np.maximum(den, 1e-6), np.nan)
    return F.regrid_to(-off, xo, yo, Xt, Yt, order=1)     # -slantRange = toward-sat LOS


def main():
    os.makedirs(FIGDIR, exist_ok=True)
    t = Transformer.from_crs(4326, OK.UTM, always_xy=True)
    path = sorted(glob.glob(F.COS))[0]
    print("[rebuild]", os.path.basename(path))
    f = h5py.File(path, "r")
    x = f[F.G + "xCoordinates"][:].astype("float64"); y = f[F.G + "yCoordinates"][:].astype("float64")
    unw = f[F.G + "unwrappedPhase"][:].astype("float32"); iono = f[F.G + "ionospherePhaseScreen"][:].astype("float32")
    coh = f[F.G + "coherenceMagnitude"][:].astype("float32"); cc = f[F.G + "connectedComponents"][:]
    f.close()
    los = (unw - np.where(np.isfinite(iono), iono, 0.0)) * F.K
    rel = (coh >= F.COH_MIN) & (cc > 0) & np.isfinite(los); los = np.where(rel, los, np.nan)
    Xt, Yt = np.meshgrid(x, y)
    off_detr = F.load_offset_LOS(Xt, Yt)      # plane-detrended: used only to pick fringe integers
    O = raw_offset_los(Xt, Yt)                # RAW offset LOS: the near-fault field

    rux, ruy = t.transform(F.REF_LON, F.REF_LAT)
    ix = int(np.argmin(np.abs(x - rux))); iy = int(np.argmin(np.abs(y - ruy)))

    # ---- bridged phase field, ref R (same recipe as fix_unwrapping) ----
    anchor = int(cc[iy, ix])
    base = float(np.nanmedian((los - off_detr)[rel & (cc == anchor) & np.isfinite(off_detr)]))
    labs, cnts = np.unique(cc[rel], return_counts=True)
    comps = [int(l) for l, n in zip(labs, cnts) if l > 0 and n >= F.MIN_COMP_PX]
    losB = np.full_like(los, np.nan)
    for c in comps:
        mc = rel & (cc == c) & np.isfinite(off_detr)
        n = int(round((float(np.nanmedian((los - off_detr)[mc])) - base) / FR))
        losB[rel & (cc == c)] = (los - n * FR)[rel & (cc == c)]

    def ref_R(a):
        sl = (slice(iy - 3, iy + 4), slice(ix - 3, ix + 4))
        return a - np.nanmedian(a[sl])
    P = ref_R(losB)

    # ---- Okada model LOS, ref R (validation arbiter) ----
    fx, fy = t.transform(OK.F_LON, OK.F_LAT)
    uE, uN, uU = OK.okada85(Xt - fx, Yt - fy, OK.F_DEPTH_KM * 1e3, OK.STRIKE, OK.DIP,
                            OK.L_KM * 1e3, OK.W_KM * 1e3, OK.RAKE, OK.SLIP_M, 0.0, OK.NU)
    lx, ly, lz = OK.look_vector_at(OK.EPI_LON, OK.EPI_LAT)
    M = ref_R(100.0 * (lx * uE + ly * uN + lz * uU))

    ex, ey = t.transform(OK.EPI_LON, OK.EPI_LAT)
    dist = np.hypot((Xt - ex) / 1000.0, (Yt - ey) / 1000.0)

    # ---- calibrate O onto the phase datum (constant) in the overlap ring ----
    ring = (dist >= RING[0]) & (dist < RING[1]) & np.isfinite(O) & np.isfinite(P)
    cshift = float(np.nanmedian((P - O)[ring]))
    ring_corr = float(np.corrcoef(O[ring] - O[ring].mean(), P[ring] - P[ring].mean())[0, 1])
    O_cal = O + cshift

    # ---- merge: offsets near, phase far, linear blend between ----
    # wfar: 0 near -> O ; 1 far -> P. Where both are valid, blend. Where only one is valid,
    # fall back to it, BUT only let the (noise-dominated) offsets fill gaps inside the near/
    # blend zone (dist <= R_FAR); beyond that the far field is phase-only, so the hybrid
    # footprint equals the phase footprint there and the far-field Okada tie is unchanged.
    wfar = np.clip((dist - R_NEAR) / (R_FAR - R_NEAR), 0.0, 1.0)
    near_zone = dist <= R_FAR
    H = np.where(np.isfinite(O_cal) & np.isfinite(P), (1 - wfar) * O_cal + wfar * P,
                 np.where(np.isfinite(P), P,
                          np.where(near_zone, O_cal, np.nan)))

    # ---- validation vs Okada (detrended corr within each band) ----
    def c_(a, b, m):
        aa, bb = a[m], b[m]
        return float(np.corrcoef(aa - aa.mean(), bb - bb.mean())[0, 1]) if m.sum() > 100 else float("nan")
    bands = {"near_le20": dist <= 20, "mid_20_35": (dist > 20) & (dist <= 35), "far_gt35": dist > 35}
    val = {}
    for name, bm in bands.items():
        mP = bm & np.isfinite(P) & np.isfinite(M)
        mH = bm & np.isfinite(H) & np.isfinite(M)
        mO = bm & np.isfinite(O_cal) & np.isfinite(M)
        val[name] = {"phase": round(c_(P, M, mP), 3), "offset": round(c_(O_cal, M, mO), 3),
                     "hybrid": round(c_(H, M, mH), 3), "n": int(mH.sum())}

    # the REAL near-fault validator: where does the phase converge to the offset truth?
    # (the uniform Okada model has an artificial sharp fault-trench and is a weak near-field
    #  arbiter; phase-vs-offset agreement by distance is the data-driven evidence.)
    conv = {}
    for lo, hi in [(0, 8), (8, 13), (13, 18), (18, 23), (23, 28), (28, 36), (36, 45)]:
        m = (dist >= lo) & (dist < hi) & np.isfinite(P) & np.isfinite(O_cal)
        if m.sum() > 300:
            conv["%d_%d" % (lo, hi)] = {"corr_phase_offset": round(c_(P, O_cal, m), 3),
                                        "median_abs_diff_cm": round(float(np.nanmedian(np.abs(P - O_cal)[m])), 1),
                                        "n": int(m.sum())}

    # ---- across-fault step (comp3 N minus comp4 S, near<=25) from each field ----
    near = dist <= 25
    def blockmed(fld, comp):
        m = rel & (cc == comp) & near & np.isfinite(fld)
        return float(np.nanmedian(fld[m]))
    step = {"phase_cm": round(blockmed(P, 3) - blockmed(P, 4), 1),
            "offset_cm": round(blockmed(O_cal, 3) - blockmed(O_cal, 4), 1),
            "hybrid_cm": round(blockmed(H, 3) - blockmed(H, 4), 1)}

    # ---- absolute tie (same Okada offset at R as the phase product) ----
    ot = json.load(open(os.path.join(DATADIR, "okada_tie.json")))
    offset_R = float(ot["absolute_offset_cm_at_R"])

    stats = {
        "reference_point_R": [F.REF_LON, F.REF_LAT],
        "merge": {"offsets_le_km": R_NEAR, "phase_ge_km": R_FAR, "blend_between": True},
        "offset_to_phase_calibration": {"ring_km": list(RING), "const_shift_cm": round(cshift, 2),
                                        "ring_corr": round(ring_corr, 3), "n_ring": int(ring.sum())},
        "phase_vs_offset_convergence_by_distance": conv,
        "validation_vs_okada_corr_by_band": val,
        "okada_near_field_caveat": ("uniform Okada has an artificial sharp fault-trench; its "
                                    "near-field corr is a weak arbiter. The data-driven validator "
                                    "is phase_vs_offset_convergence: phase is anti-correlated with "
                                    "the offset truth (corrupt) to ~20 km and reliable (corr>0.9) "
                                    "from ~26 km, which sets the merge radii."),
        "across_fault_step_cm": step,
        "absolute_offset_cm_at_R": offset_R,
        "finding": ("Near-fault LOS rebuilt from slant-range pixel offsets (the near-fault truth; "
                    "they agree with the phase at corr %.2f in the 26-36 km ring). Across-fault "
                    "step corrected from %s cm (corrupt phase) to %s cm (pure offset) / %s cm "
                    "(hybrid, diluted by the 20-26 km blend). Far-field unchanged, so the R/Okada "
                    "tie, iono fix and point-P time-series are preserved."
                    % (ring_corr, step["phase_cm"], step["offset_cm"], step["hybrid_cm"])),
    }
    json.dump(stats, open(os.path.join(DATADIR, "nearfault_rebuild_stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # ---- save fields (cropped to +-HALF_KM) ----
    Ekm = (Xt - ex) / 1000.0; Nkm = (Yt - ey) / 1000.0
    cm = np.abs(Ekm[0]) <= F.HALF_KM; rm = np.abs(Nkm[:, 0]) <= F.HALF_KM
    sl = np.ix_(rm, cm)
    np.savez_compressed(os.path.join(DATADIR, "coseismic_nearfault_offset.npz"),
                        x=x[cm], y=y[rm], los_offset=O_cal[sl].astype("float32"),
                        los_abs=(O_cal[sl] + offset_R).astype("float32"),
                        offset_cm=offset_R, ref=[F.REF_LON, F.REF_LAT])
    np.savez_compressed(os.path.join(DATADIR, "coseismic_hybrid_field.npz"),
                        x=x[cm], y=y[rm], los_hybrid=H[sl].astype("float32"),
                        los_abs=(H[sl] + offset_R).astype("float32"),
                        offset_cm=offset_R, ref=[F.REF_LON, F.REF_LAT],
                        across_fault_step_cm=step["hybrid_cm"])
    print("wrote coseismic_nearfault_offset.npz, coseismic_hybrid_field.npz")

    # ---- figure ----
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [(x[0] - ex) / 1000, (x[-1] - ex) / 1000, (y[-1] - ey) / 1000, (y[0] - ey) / 1000]
    HK = 35
    fig, ax = plt.subplots(1, 4, figsize=(21, 5.6), dpi=150)
    v = 120
    def pan(a, arr, ttl):
        im = a.imshow(arr, extent=ext, origin="upper", cmap="RdBu_r", vmin=-v, vmax=v)
        a.plot(0, 0, "*", ms=13, mfc="#fd0", mec="k"); a.set_xlim(-HK, HK); a.set_ylim(-HK, HK)
        a.set_title(ttl); fig.colorbar(im, ax=a, shrink=0.8, label="LOS (cm)")
        a.set_xlabel("E of epi (km)"); a.set_ylabel("N of epi (km)")
    pan(ax[0], P, "OLD: bridged PHASE (corrupt near-fault)")
    pan(ax[1], O_cal, "pixel OFFSET LOS (near-fault truth)")
    pan(ax[2], H, "HYBRID: offset(near)+phase(far)")
    pan(ax[3], M, "Okada model (validation)")
    fig.suptitle("Near-fault LOS rebuild from pixel offsets - across-fault step %s cm "
                 "(was %s cm from corrupt phase) | offset<->phase agree at corr %.2f in the 26-36 km ring"
                 % (step["hybrid_cm"], step["phase_cm"], ring_corr),
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(FIGDIR, "fig_nearfault_offset_rebuild.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
