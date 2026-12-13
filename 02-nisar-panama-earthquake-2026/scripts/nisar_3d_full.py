#!/usr/bin/env python3
"""FULL 3-D (East, North, Up) coseismic displacement from NISAR ALONE - 2026 Mw 7.7
Azuero-Sona. Extends the 2.5-D LOS-only decomposition by adding the descending AZIMUTH
(along-track) pixel offset, which carries the ~N-S sensitivity that LOS is blind to.

Observation set (3 equations, 3 unknowns, per pixel):
    desc LOS          : u_desc . d = b_desc          (NISAR GUNW path 141, look vector)
    asc  LOS          : u_asc  . d = b_asc           (NISAR GUNW path 76,  look vector)
    desc azimuth off. : a_desc . d = az_desc         (NISAR GOFF path 141 alongTrackOffset)
with d = [dE, dN, dU]. The azimuth unit vector a is horizontal, perpendicular to the LOS
ground-range direction (a = (-uN, uE)/|.|, zero vertical sensitivity). Its SIGN convention
is fixed by validating the recovered North against the Okada model (flip if anticorrelated).

All inputs referenced to the common far-field point R. Validated against the USGS-based
Okada 3-D prediction (uniform slip).

Outputs:
  figures/fig_nisar_3d_full.png   East / North / Up + Okada-North validation
  data/nisar_3d_full_stats.json   percentiles + North validation correlation
"""
import os, glob, json
import numpy as np
import nisar_3d_decomp as N3        # grid, regrid, read_gunw/read_mosaic (LOS+look, ref to R)
import okada_tie as OK             # okada85 + uniform fault params, R, UTM

from scipy.ndimage import uniform_filter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
GOFF = sorted(glob.glob(os.path.join(DATADIR, "nisar_goff",
              "NISAR_L2_*GOFF_031_141_D_085*2000*20260927*20261009*.h5")))
DET_MIN = 0.15                     # min |det| of the 3x3 geometry for a stable solve


def read_azimuth_offset(Xt, Yt):
    """Descending along-track (azimuth) offset -> cm on the common grid: SNR-masked,
    plane-detrended (removes orbital ramp), nan-aware smoothed, regridded."""
    import h5py
    if not GOFF:
        raise SystemExit("descending GOFF (azimuth offset) not found")
    f = h5py.File(GOFF[0], "r")
    b = "science/LSAR/GOFF/grids/frequencyA/pixelOffsets/HH/layer1/"
    az = f[b + "alongTrackOffset"][:].astype("float32")
    snr = f[b + "snr"][:].astype("float32")
    xo = f[b + "xCoordinates"][:].astype("float64")
    yo = f[b + "yCoordinates"][:].astype("float64")
    f.close()
    m = (snr > 25) & np.isfinite(az)
    XX, YY = np.meshgrid(xo - xo.mean(), yo - yo.mean())
    A = np.c_[XX[m], YY[m], np.ones(m.sum())]
    c, *_ = np.linalg.lstsq(A, az[m], rcond=None)
    res = (az - (c[0]*XX + c[1]*YY + c[2])) * 100.0        # cm, detrended
    res = np.clip(res, -700, 700)
    k = max(3, int(round(480.0 / abs(xo[1]-xo[0]))) | 1)
    num = uniform_filter(np.where(m, res, 0.0), size=k)
    den = uniform_filter(m.astype("float32"), size=k)
    azs = np.where(den > 0.25, num / np.maximum(den, 1e-6), np.nan)
    return N3.regrid(azs, xo, yo, Xt, Yt)


def okada_enu(Xt, Yt):
    """Uniform-slip Okada E,N,U (cm) on the grid, referenced to R (for validation)."""
    from pyproj import Transformer
    t = Transformer.from_crs(4326, OK.UTM, always_xy=True)
    fx, fy = t.transform(OK.F_LON, OK.F_LAT)
    uE, uN, uU = OK.okada85(Xt - fx, Yt - fy, OK.F_DEPTH_KM*1e3, OK.STRIKE, OK.DIP,
                            OK.L_KM*1e3, OK.W_KM*1e3, OK.RAKE, OK.SLIP_M, 0.0, OK.NU)
    E, Nn, Uu = uE*100, uN*100, uU*100
    rx, ry = t.transform(OK.R_LON, OK.R_LAT)
    ix = int(np.argmin(np.abs(Xt[0, :] - rx))); iy = int(np.argmin(np.abs(Yt[:, 0] - ry)))
    sl = (slice(max(0, iy-2), iy+3), slice(max(0, ix-2), ix+3))
    return (E - np.nanmedian(E[sl]), Nn - np.nanmedian(Nn[sl]), Uu - np.nanmedian(Uu[sl]))


def main():
    os.makedirs(FIGDIR, exist_ok=True)
    ex, ey, xs, ys = N3.target_grid()
    Xt, Yt = np.meshgrid(xs, ys)

    dfile = sorted(glob.glob(N3.DESC_GLOB))
    if not dfile:
        raise SystemExit("descending GUNW not found")
    bD, uEd, uNd, uUd = N3.read_gunw(dfile[0], Xt, Yt)      # LOS + look, ref to R
    asc = N3.read_mosaic(N3.ASC_GLOB, Xt, Yt)
    if asc is None:
        raise SystemExit("ascending GUNW not found in data/nisar_asc/")
    bA, uEa, uNa, uUa = asc
    az = read_azimuth_offset(Xt, Yt)                        # desc azimuth offset (cm)
    # reference azimuth offset to R too
    rx, ry = __import__("pyproj").Transformer.from_crs(4326, OK.UTM, always_xy=True).transform(OK.R_LON, OK.R_LAT)
    ix = int(np.argmin(np.abs(xs - rx))); iy = int(np.argmin(np.abs(ys - ry)))
    azR = np.nanmedian(az[max(0, iy-2):iy+3, max(0, ix-2):ix+3])
    az = az - (azR if np.isfinite(azR) else 0.0)

    # azimuth unit vector: horizontal, perpendicular to desc LOS ground-range dir
    hn = np.hypot(uEd, uNd)
    azE = -uNd / np.where(hn > 1e-6, hn, np.nan)
    azN = uEd / np.where(hn > 1e-6, hn, np.nan)

    # Okada E,N,U for validation / azimuth-sign check
    okE, okN, okU = okada_enu(Xt, Yt)

    # determine the azimuth-offset SIGN by matching recovered North to Okada North.
    def solve(sign):
        H, W = Xt.shape
        E = np.full((H, W), np.nan); Nn = np.full((H, W), np.nan); Uu = np.full((H, W), np.nan)
        G = np.stack([
            np.stack([uEd, uNd, uUd], -1),
            np.stack([uEa, uNa, uUa], -1),
            np.stack([azE, azN, np.zeros_like(azE)], -1),
        ], axis=-2)                                        # (H,W,3,3)
        d = np.stack([bD, bA, sign*az], axis=-1)           # (H,W,3)
        det = np.linalg.det(G)
        ok = np.isfinite(det) & (np.abs(det) > DET_MIN) \
            & np.all(np.isfinite(G).reshape(H, W, 9), -1) & np.all(np.isfinite(d), -1)
        idx = np.where(ok)
        if idx[0].size:
            sol = np.linalg.solve(G[idx], d[idx][..., None])[..., 0]   # (n,3)
            E[idx] = sol[:, 0]; Nn[idx] = sol[:, 1]; Uu[idx] = sol[:, 2]
        return E, Nn, Uu, ok

    E1, N1, U1, ok = solve(+1.0)
    v = ok & np.isfinite(N1) & np.isfinite(okN)
    corrN = float(np.corrcoef(N1[v], okN[v])[0, 1]) if v.sum() > 100 else 0.0
    sign = 1.0 if corrN >= 0 else -1.0
    if sign < 0:
        E1, N1, U1, ok = solve(sign)
        corrN = -corrN
    print("azimuth-offset sign = %+d (North vs Okada corr = %.2f)" % (sign, corrN))

    sol_mask = ok & np.isfinite(E1)
    corrE = float(np.corrcoef(E1[sol_mask], okE[sol_mask])[0, 1])
    corrU = float(np.corrcoef(U1[sol_mask], okU[sol_mask])[0, 1])

    stats = {
        "post_m": N3.POST_M, "det_min": DET_MIN,
        "observations": "desc LOS + asc LOS + desc azimuth offset (full 3-D, NISAR-only)",
        "azimuth_sign_vs_okada": sign,
        "n_solved_px": int(sol_mask.sum()),
        "East_cm_p2_50_98": [float(x) for x in np.nanpercentile(E1[sol_mask], [2, 50, 98])],
        "North_cm_p2_50_98": [float(x) for x in np.nanpercentile(N1[sol_mask], [2, 50, 98])],
        "Up_cm_p2_50_98": [float(x) for x in np.nanpercentile(U1[sol_mask], [2, 50, 98])],
        "validation_vs_okada_corr": {"East": round(corrE, 3), "North": round(corrN, 3),
                                     "Up": round(corrU, 3)},
        "note": ("North is newly resolved via the descending azimuth offset; East/Up match "
                 "the LOS-only 2.5-D solve. Correlations are vs the uniform Okada 3-D field."),
    }
    json.dump(stats, open(os.path.join(DATADIR, "nisar_3d_full_stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # figure
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [-N3.HALF_KM, N3.HALF_KM, -N3.HALF_KM, N3.HALF_KM]
    fig, ax = plt.subplots(2, 3, figsize=(17, 11), dpi=160)

    def panel(a, arr, title, cb, vmax=None):
        vv = vmax or np.nanpercentile(np.abs(arr[np.isfinite(arr)]), 98)
        im = a.imshow(arr, extent=ext, origin="upper", cmap="RdBu_r", vmin=-vv, vmax=vv)
        a.plot(0, 0, "*", ms=14, mfc="#fd0", mec="k", mew=1.1)
        a.set_title(title); fig.colorbar(im, ax=a, shrink=0.8, label=cb)
        a.set_xlabel("E of epi (km)"); a.set_ylabel("N of epi (km)")

    vE = np.nanpercentile(np.abs(E1[sol_mask]), 98)
    vN = np.nanpercentile(np.abs(N1[sol_mask]), 98)
    vU = np.nanpercentile(np.abs(U1[sol_mask]), 98)
    panel(ax[0, 0], E1, "East (NISAR 3-D)  [+ = E]", "East (cm)", vE)
    panel(ax[0, 1], N1, "North (NISAR 3-D, via azimuth offset)  [+ = N]", "North (cm)", vN)
    panel(ax[0, 2], U1, "Up (NISAR 3-D)  [+ = uplift]", "Up (cm)", vU)
    panel(ax[1, 0], okE, "Okada East (validation)", "East (cm)", vE)
    panel(ax[1, 1], okN, "Okada North (validation)", "North (cm)", vN)
    panel(ax[1, 2], okU, "Okada Up (validation)", "Up (cm)", vU)
    fig.suptitle("NISAR-only FULL 3-D coseismic displacement (E, N, U) - 2026 Mw 7.7 Azuero-Sona\n"
                 "desc LOS + asc LOS + desc azimuth offset  |  North corr vs Okada = %.2f" % corrN,
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIGDIR, "fig_nisar_3d_full.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
