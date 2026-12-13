#!/usr/bin/env python3
"""Horizontal (East, North) coseismic displacement from NISAR descending pixel
offsets alone - the 2026 Mw 7.7 Azuero-Sona earthquake.

Rationale: the ascending passes post-date the mainshock (near-field decorrelated /
not unwrapped), so a clean asc+desc 2.5-D is not possible here. But the SINGLE
excellent descending geometry carries two near-orthogonal horizontal measurements:
  range offset   (slant-range)  - East-West sensitive  (LOS horiz = (-0.64, +0.17))
  azimuth offset (along-track)  - purely horizontal, ~North-South ((-0.22, -0.97))
Together they resolve the full horizontal field, including the North component that
LOS phase cannot see. Vertical is assumed ~0 (justified: strike-slip) - the residual
U leaks mostly into East (caveat).

  range_off  : u_R . d = -(slantRangeOffset)      [u_R = LOS unit vec, ground->sat]
  azimuth_off: u_A . d = +(alongTrackOffset)      [u_A = along-track unit vec]
  assume U=0 ->  [uE uN; aE aN] [E; N] = [u_R.d ; u_A.d]

Inputs (already in data/): descending GOFF (09-27/10-09) + descending GUNW (look vecs).
Output: figures/fig_offset_horizontal.png , data/offset_horizontal_stats.json
"""
import os, glob, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
EPI_LON, EPI_LAT = -80.757, 7.607
UTM = 32617
HALF_KM = 55.0
POST_M = 80.0                       # GOFF native posting
SNR_MIN = 25.0
SMOOTH_M = 480.0                    # nan-aware box smoothing of offsets
DET_MIN = 0.3

GOFF_GLOB = os.path.join(DATADIR, "nisar_goff", "NISAR_L2_*GOFF_031_141_D_085*2000*20260927*20261009*.h5")
GUNW_GLOB = os.path.join(DATADIR, "NISAR_L2_*GUNW_031_141_D_085*2000*20260927*20261009*.h5")

# -------------------------------------------------- grid + resampling
def target_grid():
    from pyproj import Transformer
    ex, ey = Transformer.from_crs(4326, UTM, always_xy=True).transform(EPI_LON, EPI_LAT)
    h = HALF_KM * 1000.0
    xs = np.arange(ex - h, ex + h, POST_M)
    ys = np.arange(ey + h, ey - h, -POST_M)
    return ex, ey, xs, ys

def regrid(arr, x, y, Xt, Yt):
    from scipy.ndimage import map_coordinates
    if x[1] < x[0]: x = x[::-1]; arr = arr[:, ::-1]
    if y[1] < y[0]: y = y[::-1]; arr = arr[::-1, :]
    dx = x[1] - x[0]; dy = y[1] - y[0]
    cols = (Xt - x[0]) / dx; rows = (Yt - y[0]) / dy
    out = map_coordinates(np.nan_to_num(arr, nan=0.0), [rows, cols], order=1,
                          mode="constant", cval=np.nan)
    nn = map_coordinates((~np.isfinite(arr)).astype("float32"), [rows, cols],
                         order=1, mode="constant", cval=1.0)
    out[nn > 0.01] = np.nan
    return out

# -------------------------------------------------- process one offset layer
def clean_offset(off, mask, x, y):
    """Plane-detrend (remove orbital/iono ramp) over masked pixels, then nan-aware
    box-smooth. Returns a denoised field in cm on the native grid (NaN where masked)."""
    from scipy.ndimage import uniform_filter
    ex = np.mean(x); ey = np.mean(y)
    XX, YY = np.meshgrid(x - ex, y - ey)
    A = np.c_[XX[mask], YY[mask], np.ones(mask.sum())]
    c, *_ = np.linalg.lstsq(A, off[mask], rcond=None)
    res = (off - (c[0] * XX + c[1] * YY + c[2])) * 100.0        # cm
    res = np.clip(res, -700, 700)
    native = abs(x[1] - x[0])
    k = max(3, int(round(SMOOTH_M / native)) | 1)
    num = uniform_filter(np.where(mask, res, 0.0), size=k)
    den = uniform_filter(mask.astype("float32"), size=k)
    return np.where(den > 0.25, num / np.maximum(den, 1e-6), np.nan)

# -------------------------------------------------- read offsets + look vectors
def read_inputs(Xt, Yt):
    import h5py
    gf = sorted(glob.glob(GOFF_GLOB))[0]
    print("[off] ", os.path.basename(gf))
    f = h5py.File(gf, "r")
    b = "science/LSAR/GOFF/grids/frequencyA/pixelOffsets/HH/layer1/"
    rng = f[b + "slantRangeOffset"][:].astype("float32")
    azi = f[b + "alongTrackOffset"][:].astype("float32")
    snr = f[b + "snr"][:].astype("float32")
    x = f[b + "xCoordinates"][:].astype("float64")
    y = f[b + "yCoordinates"][:].astype("float64")
    f.close()
    m = (snr > SNR_MIN) & np.isfinite(rng) & np.isfinite(azi)
    rng_c = clean_offset(rng, m, x, y)
    azi_c = clean_offset(azi, m, x, y)
    # u_R.d = -(range) ; u_A.d = +(azimuth)
    rhs_R = regrid(-rng_c, x, y, Xt, Yt)
    rhs_A = regrid(azi_c, x, y, Xt, Yt)
    rhs_R -= np.nanmedian(rhs_R); rhs_A -= np.nanmedian(rhs_A)

    # look vectors from the descending GUNW radarGrid (height layer 0)
    gw = sorted(glob.glob(GUNW_GLOB))[0]
    g = h5py.File(gw, "r")
    rg = "science/LSAR/GUNW/metadata/radarGrid/"
    rgx = g[rg + "xCoordinates"][:].astype("float64")
    rgy = g[rg + "yCoordinates"][:].astype("float64")
    uE = regrid(g[rg + "losUnitVectorX"][0].astype("float32"), rgx, rgy, Xt, Yt)
    uN = regrid(g[rg + "losUnitVectorY"][0].astype("float32"), rgx, rgy, Xt, Yt)
    aE = regrid(g[rg + "alongTrackUnitVectorX"][0].astype("float32"), rgx, rgy, Xt, Yt)
    aN = regrid(g[rg + "alongTrackUnitVectorY"][0].astype("float32"), rgx, rgy, Xt, Yt)
    g.close()
    return rhs_R, rhs_A, uE, uN, aE, aN

# -------------------------------------------------- solve E, N (assume U=0)
def solve_EN(rhs_R, rhs_A, uE, uN, aE, aN):
    det = uE * aN - uN * aE
    bad = ~np.isfinite(rhs_R) | ~np.isfinite(rhs_A) | (np.abs(det) < DET_MIN)
    det = np.where(bad, np.nan, det)
    East = (aN * rhs_R - uN * rhs_A) / det
    North = (-aE * rhs_R + uE * rhs_A) / det
    return East, North

# -------------------------------------------------- main
def main():
    os.makedirs(FIGDIR, exist_ok=True)
    ex, ey, xs, ys = target_grid()
    Xt, Yt = np.meshgrid(xs, ys)
    rhs_R, rhs_A, uE, uN, aE, aN = read_inputs(Xt, Yt)
    East, North = solve_EN(rhs_R, rhs_A, uE, uN, aE, aN)
    mag = np.hypot(East, North)

    ok = np.isfinite(East)
    stats = {
        "post_m": POST_M, "snr_min": SNR_MIN, "smooth_m": SMOOTH_M,
        "n_px": int(ok.sum()),
        "East_cm_p2_50_98": [float(v) for v in np.nanpercentile(East, [2, 50, 98])],
        "North_cm_p2_50_98": [float(v) for v in np.nanpercentile(North, [2, 50, 98])],
        "horiz_mag_p50_98_max": [float(np.nanpercentile(mag, 50)),
                                 float(np.nanpercentile(mag, 98)),
                                 float(np.nanmax(mag))],
        "note": "U assumed 0 (strike-slip); residual vertical leaks mainly into East",
    }
    json.dump(stats, open(os.path.join(DATADIR, "offset_horizontal_stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # figure
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [-HALF_KM, HALF_KM, -HALF_KM, HALF_KM]
    fig, ax = plt.subplots(1, 3, figsize=(17.5, 6.2), dpi=160)

    def comp(a, arr, title, cb):
        v = np.nanpercentile(np.abs(arr), 98)
        im = a.imshow(arr, extent=ext, origin="upper", cmap="RdBu_r", vmin=-v, vmax=v)
        a.plot(0, 0, "*", ms=15, mfc="#fd0", mec="k", mew=1.2)
        a.set_title(title); fig.colorbar(im, ax=a, shrink=0.8, label=cb)
        a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")

    comp(ax[0], East, "East displacement", "East (cm)  [+ east]")
    comp(ax[1], North, "North displacement", "North (cm)  [+ north]")
    # magnitude + horizontal vectors
    vm = np.nanpercentile(mag, 98)
    im = ax[2].imshow(mag, extent=ext, origin="upper", cmap="magma", vmin=0, vmax=vm)
    s = max(1, East.shape[0] // 22)
    yy, xx = np.mgrid[0:East.shape[0]:s, 0:East.shape[1]:s]
    qx = np.linspace(-HALF_KM, HALF_KM, East.shape[1])[xx[0]]
    qy = np.linspace(HALF_KM, -HALF_KM, East.shape[0])[yy[:, 0]]
    QX, QY = np.meshgrid(qx, qy)
    ax[2].quiver(QX, QY, East[yy, xx], North[yy, xx], color="cyan",
                 scale=2500, width=0.003)
    ax[2].plot(0, 0, "*", ms=15, mfc="#fd0", mec="k", mew=1.2)
    ax[2].set_title("horizontal magnitude + vectors")
    fig.colorbar(im, ax=ax[2], shrink=0.8, label="|horizontal| (cm)")
    ax[2].set_xlabel("E of epicenter (km)"); ax[2].set_ylabel("N of epicenter (km)")

    fig.suptitle("NISAR descending pixel-offset horizontal field - 2026 Mw 7.7 "
                 "Azuero-Sona earthquake\nrange + azimuth offsets, path 141 (09-27/10-09), "
                 "U assumed 0", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    out = os.path.join(FIGDIR, "fig_offset_horizontal.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)
    print("wrote", os.path.join(DATADIR, "offset_horizontal_stats.json"))

if __name__ == "__main__":
    main()
