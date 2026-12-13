#!/usr/bin/env python3
"""Fix the fragmented unwrapping of the NISAR coseismic interferogram.

The coseismic pair (09-27/10-09) unwraps into disconnected connectedComponents, each
with its OWN integer-cycle (2pi) datum. The fault separates the signal into:
  component 3  = north block (112k px, 88% near-fault, the main signal)
  component 4  = south block (76k px, contains the reference point P)
so the across-fault displacement is an ambiguous cross-component difference and the
raw "P-referenced" LOS is not trustworthy.

Two products:
  A) LARGEST COMPONENT, re-referenced within itself (the requested fix): take the
     largest reliable near-fault component (comp 3) and reference to its own far-field
     edge. Internally 2pi-consistent, but covers one block only.
  B) OFFSET-BRIDGED full field (the complete fix): the GOFF slant-range pixel offsets
     are continuous (no phase unwrapping, no 2pi), so they tie the components to one
     datum. For each reliable component we remove median(phase_LOS - offset_LOS), which
     aligns every component to the common offset baseline; phase then supplies the
     high-res detail, offsets the low-res cross-fault tie. Then reference to P.
     -> recovers the across-fault step with a single, consistent datum.

Ionosphere screen is subtracted first (see iono_correct.py). Works on the native GUNW
40 m grid so connectedComponents labels stay exact; the 80 m offset field is resampled
onto it (offsets are smooth, so interpolation is safe).

Output: figures/fig_fix_unwrapping.png , data/fix_unwrapping_stats.json
"""
import os, glob, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
EPI_LON, EPI_LAT = -80.757, 7.607
REF_LON, REF_LAT = -80.9014, 7.2973      # stable far-field reference R (common to all figures)
UTM = 32617
HALF_KM = 55.0
NEAR_KM = 25.0
COH_MIN = 0.3
MIN_COMP_PX = 5000            # ignore tiny components when bridging
FARFIELD_N_KM = 18.0         # within comp A, reference to pixels north of this
WL = 0.2439
K = WL / (4 * np.pi) * 100.0
G = "science/LSAR/GUNW/grids/frequencyA/unwrappedInterferogram/HH/"
COS = os.path.join(DATADIR, "NISAR_L2_*GUNW_031_141_D_085*2000*20260927*20261009*.h5")
GOFF = os.path.join(DATADIR, "nisar_goff",
                    "NISAR_L2_*GOFF_031_141_D_085*2000*20260927*20261009*.h5")


def ll_to_utm(lon, lat):
    from pyproj import Transformer
    return Transformer.from_crs(4326, UTM, always_xy=True).transform(lon, lat)


def regrid_to(arr, xs, ys, Xt, Yt, order=1):
    """Resample arr(ys,xs) onto target coords Xt,Yt (same meshgrid shape)."""
    from scipy.ndimage import map_coordinates
    x, y, a = xs, ys, arr
    if x[1] < x[0]: x = x[::-1]; a = a[:, ::-1]
    if y[1] < y[0]: y = y[::-1]; a = a[::-1, :]
    cols = (Xt - x[0]) / (x[1] - x[0]); rows = (Yt - y[0]) / (y[1] - y[0])
    out = map_coordinates(np.nan_to_num(a, nan=0.0), [rows, cols], order=order,
                          mode="constant", cval=np.nan)
    nn = map_coordinates((~np.isfinite(a)).astype("float32"), [rows, cols],
                         order=order, mode="constant", cval=1.0)
    out[nn > 0.01] = np.nan
    return out


def load_offset_LOS(Xt, Yt):
    """GOFF slant-range offset -> LOS-equivalent (toward-sat, cm), plane-detrended +
    smoothed, resampled to the GUNW grid. u_R . d = -(slantRangeOffset)."""
    import h5py
    from scipy.ndimage import uniform_filter
    gf = sorted(glob.glob(GOFF))
    if not gf:
        return None
    f = h5py.File(gf[0], "r")
    b = "science/LSAR/GOFF/grids/frequencyA/pixelOffsets/HH/layer1/"
    rng = f[b + "slantRangeOffset"][:].astype("float32")
    snr = f[b + "snr"][:].astype("float32")
    xo = f[b + "xCoordinates"][:].astype("float64")
    yo = f[b + "yCoordinates"][:].astype("float64")
    f.close()
    m = (snr > 25) & np.isfinite(rng)
    XX, YY = np.meshgrid(xo - xo.mean(), yo - yo.mean())
    A = np.c_[XX[m], YY[m], np.ones(m.sum())]
    c, *_ = np.linalg.lstsq(A, rng[m], rcond=None)
    res = (rng - (c[0] * XX + c[1] * YY + c[2])) * 100.0        # cm
    res = np.clip(res, -700, 700)
    k = max(3, int(round(480.0 / abs(xo[1] - xo[0]))) | 1)
    num = uniform_filter(np.where(m, res, 0.0), size=k)
    den = uniform_filter(m.astype("float32"), size=k)
    off = np.where(den > 0.25, num / np.maximum(den, 1e-6), np.nan)
    off_los = -off                                              # u_R . d
    return regrid_to(off_los, xo, yo, Xt, Yt, order=1)


def main():
    import h5py
    os.makedirs(FIGDIR, exist_ok=True)
    path = sorted(glob.glob(COS))[0]
    print("[fix]", os.path.basename(path))
    f = h5py.File(path, "r")
    x = f[G + "xCoordinates"][:].astype("float64")
    y = f[G + "yCoordinates"][:].astype("float64")
    unw = f[G + "unwrappedPhase"][:].astype("float32")
    iono = f[G + "ionospherePhaseScreen"][:].astype("float32")
    coh = f[G + "coherenceMagnitude"][:].astype("float32")
    cc = f[G + "connectedComponents"][:]
    f.close()

    phase = unw - np.where(np.isfinite(iono), iono, 0.0)
    los = phase * K
    rel = (coh >= COH_MIN) & (cc > 0) & np.isfinite(los)
    los = np.where(rel, los, np.nan)

    ex, ey = ll_to_utm(EPI_LON, EPI_LAT)
    Xt, Yt = np.meshgrid(x, y)
    Ekm = (Xt - ex) / 1000.0; Nkm = (Yt - ey) / 1000.0
    dkm = np.hypot(Ekm, Nkm)
    near = dkm <= NEAR_KM

    # component inventory (near-fault, reliable)
    labs, counts = np.unique(cc[rel & near], return_counts=True)
    order = np.argsort(-counts)
    big = [(int(labs[i]), int(counts[i])) for i in order if labs[i] > 0 and counts[i] >= MIN_COMP_PX]
    print("  near-fault reliable components (id:px):", big)
    compA = big[0][0]                                  # largest near-fault component

    # ---------- raw (ambiguous) field, referenced to P as-is ----------
    def ref_at(field, lon, lat, mask):
        ux, uy = ll_to_utm(lon, lat)
        c = int(np.argmin(np.abs(x - ux))); r = int(np.argmin(np.abs(y - uy)))
        sl = (slice(max(0, r - 3), r + 4), slice(max(0, c - 3), c + 4))
        w = field[sl]; mm = mask[sl]
        return float(np.nanmedian(w[mm])) if np.any(mm) else np.nan
    raw = los - ref_at(los, REF_LON, REF_LAT, rel)

    # ---------- A) largest component, referenced within itself ----------
    mA = rel & (cc == compA)
    farA = mA & (Nkm >= FARFIELD_N_KM)
    refA = float(np.nanmedian(los[farA])) if farA.any() else float(np.nanmedian(los[mA]))
    losA = np.where(mA, los - refA, np.nan)

    # ---------- B) offset-bridged full field ----------
    # The inter-component ambiguity is an INTEGER number of fringes (1 fringe = lambda/2).
    # Use the continuous offset field ONLY to pick that integer per component, relative to
    # the anchor (P's component); keep the phase's within-component precision otherwise.
    FRINGE_CM = WL / 2 * 100.0        # 12.195 cm per 2pi
    off_los = load_offset_LOS(Xt, Yt)
    # bridge EVERY reliable component (not only near-fault ones), so the full field - and
    # the far-field reference point R, which lies outside the near-fault zone - are defined
    # on the common datum.
    all_labs, all_counts = np.unique(cc[rel], return_counts=True)
    all_comps = [int(l) for l, n in zip(all_labs, all_counts) if l > 0 and n >= MIN_COMP_PX]
    losB = np.full_like(los, np.nan)
    bridged = {}
    if off_los is not None:
        rux, ruy = ll_to_utm(REF_LON, REF_LAT)
        anchor = int(cc[np.argmin(np.abs(y - ruy)), np.argmin(np.abs(x - rux))])
        ma = rel & (cc == anchor) & np.isfinite(off_los)
        base = float(np.nanmedian(los[ma] - off_los[ma]))     # anchor's phase-offset bias
        for c_id in all_comps:
            mc = rel & (cc == c_id) & np.isfinite(off_los)
            if mc.sum() < MIN_COMP_PX:
                continue
            d = float(np.nanmedian(los[mc] - off_los[mc])) - base
            n = int(round(d / FRINGE_CM))                     # integer fringes vs anchor
            shift = n * FRINGE_CM
            losB[rel & (cc == c_id)] = (los - shift)[rel & (cc == c_id)]
            bridged[str(c_id)] = {"fringes": n, "cm": round(shift, 1)}
        # all components now share the anchor datum -> reference to R (far-field)
        losB = losB - ref_at(losB, REF_LON, REF_LAT, np.isfinite(losB))
    print("  per-component integer-fringe shift removed:", bridged)

    # ---------- across-fault step: the two largest near-fault blocks (ref-independent) ----
    anchor_c = int(cc[np.argmin(np.abs(y - ll_to_utm(REF_LON, REF_LAT)[1])),
                      np.argmin(np.abs(x - ll_to_utm(REF_LON, REF_LAT)[0]))])
    compB2 = big[1][0] if len(big) > 1 else compA
    def block_med(field, comp):
        m = np.isfinite(field) & (cc == comp) & near
        return float(np.nanmedian(field[m])) if m.any() else np.nan
    step_raw = block_med(raw, compA) - block_med(raw, compB2)
    step_B = block_med(losB, compA) - block_med(losB, compB2) if off_los is not None else None

    stats = {
        "coseismic_pair": "20260927/20261009", "coh_min": COH_MIN,
        "largest_component_id": compA, "reference_R_component_id": anchor_c,
        "across_fault_blocks": [compA, compB2], "reference_point_R": [REF_LON, REF_LAT],
        "near_fault_components": big,
        "A_largest_component": {
            "n_px": int(mA.sum()),
            "los_cm_p2_50_98": [float(np.nanpercentile(losA[mA], q)) for q in (2, 50, 98)],
            "reference": "far-field north edge of the component (N>=%g km)" % FARFIELD_N_KM,
        },
        "B_offset_bridged": None if off_los is None else {
            "n_px": int(np.isfinite(losB).sum()),
            "fringe_cm": round(WL / 2 * 100.0, 3),
            "per_component_integer_fringe_shift": bridged,
            "los_cm_p2_50_98": [float(np.nanpercentile(losB[np.isfinite(losB)], q)) for q in (2, 50, 98)],
            "reference": "far-field point R, after bridging to the offset datum",
        },
        "across_fault_step_cm": {
            "raw_cross_component_AMBIGUOUS": round(step_raw, 1),
            "offset_bridged_consistent": None if step_B is None else round(step_B, 1),
            "note": ("raw step is a difference of two independent 2pi datums (unreliable); "
                     "bridged step ties both blocks to the continuous offset field"),
        },
    }
    json.dump(stats, open(os.path.join(DATADIR, "fix_unwrapping_stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # ---------- save the bridged + iono-corrected field for the pub figures ----------
    # crop to +-HALF_KM around the epicenter to keep the file small
    cm = (np.abs(Ekm[0, :]) <= HALF_KM)
    rm = (np.abs(Nkm[:, 0]) <= HALF_KM)
    np.savez_compressed(
        os.path.join(DATADIR, "coseismic_bridged_field.npz"),
        x=x[cm], y=y[rm], losB=losB[np.ix_(rm, cm)].astype("float32"),
        coh=coh[np.ix_(rm, cm)].astype("float32"),
        fringe_cm=WL / 2 * 100.0, epi_lon=EPI_LON, epi_lat=EPI_LAT,
        across_fault_step_cm=step_B if step_B is not None else np.nan)
    print("wrote", os.path.join(DATADIR, "coseismic_bridged_field.npz"))

    # ---------- figure ----------
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [(x[0] - ex) / 1000, (x[-1] - ex) / 1000, (y[-1] - ey) / 1000, (y[0] - ey) / 1000]
    pe = (ll_to_utm(REF_LON, REF_LAT)[0] - ex) / 1000
    pn = (ll_to_utm(REF_LON, REF_LAT)[1] - ey) / 1000
    fig, ax = plt.subplots(1, 3, figsize=(17.5, 6.0), dpi=160)
    v = np.nanpercentile(np.abs(losA[mA]), 98)

    def pan(a, arr, title):
        im = a.imshow(arr, extent=ext, origin="upper", cmap="RdBu_r", vmin=-v, vmax=v)
        a.plot(0, 0, "*", ms=15, mfc="#fd0", mec="k", mew=1.2)
        a.plot(pe, pn, "o", ms=10, mfc="#0ff", mec="k", mew=1.2)
        a.set_xlim(-HALF_KM, HALF_KM); a.set_ylim(-HALF_KM, HALF_KM)
        a.set_title(title); fig.colorbar(im, ax=a, shrink=0.8, label="LOS (cm)")
        a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")

    pan(ax[0], raw, "RAW (R-referenced)\ncross-component = 2pi-AMBIGUOUS")
    pan(ax[1], losA, "A) largest component only\n(ref within component, 2pi-safe)")
    pan(ax[2], losB, "B) offset-bridged full field\n(common datum, ref: R)")
    fig.suptitle("NISAR coseismic LOS - unwrapping fix (09-27/10-09, path 141, iono-corrected)",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(FIGDIR, "fig_fix_unwrapping.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)
    print("wrote", os.path.join(DATADIR, "fix_unwrapping_stats.json"))


if __name__ == "__main__":
    main()
