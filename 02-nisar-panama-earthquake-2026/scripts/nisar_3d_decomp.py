#!/usr/bin/env python3
"""NISAR 2.5-D decomposition for the 2026 Mw 7.7 Azuero-Sona earthquake.

Combines the ascending and descending coseismic LOS fields (both NISAR L-band) with
their per-pixel look vectors to resolve the East and Up components of coseismic
displacement. North is not resolvable from near-polar-orbit InSAR and is dropped
(standard 2.5-D assumption) - fine here because the signal is a strike-slip field
whose horizontal motion is dominated by the East component in this geometry.

Geometry (verified): the GUNW look-unit-vector (losUnitVectorX/Y, +cos(theta) up)
points from the ground to the satellite, so  u . d = (lambda/4pi)*unwrappedPhase.
Descending looks West (uE<0), ascending looks East (uE>0): good E/U conditioning.

Inputs (auto-found in data/):
  descending : NISAR GUNW 09-27/10-09, path 141 frame 85  (the file already here)
  ascending  : NISAR GUNW 09-30/10-12, path 4 frames 5 & 6 (data/nisar_asc/, mosaicked)

Output:
  figures/fig_nisar_3d.png     East + Up maps (and the two input LOS fields)
  data/nisar_3d_stats.json     percentiles of East / Up
"""
import os, glob, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
EPI_LON, EPI_LAT = -80.757, 7.607
R_LON, R_LAT = -80.9014, 7.2973    # stable far-field reference R (common to all figures)
UTM = 32617
HALF_KM = 55.0
POST_M = 60.0                      # common grid (asc product is 40 m; 60 m is ample)
DET_MIN = 0.25                     # min |det| for a well-posed E/U solve
COH_MIN = 0.35                     # stricter: both geometries must be coherent
IONO_CORRECT = True                # subtract GUNW ionospherePhaseScreen before LOS
REQUIRE_CC = True                  # use only reliably-unwrapped pixels (connectedComponents>0)

DESC_GLOB = os.path.join(DATADIR, "NISAR_L2_*GUNW_031_141_D_085*2000*20260927*20261009*.h5")
# ascending path 76 (10-05/10-17) - best available; path 4 decorrelated near-field
ASC_GLOB = os.path.join(DATADIR, "nisar_asc", "NISAR_L2_*GUNW_032_076_A_*4000*20261005*20261017*.h5")

# -------------------------------------------------- common grid + resampling
def target_grid():
    from pyproj import Transformer
    ex, ey = Transformer.from_crs(4326, UTM, always_xy=True).transform(EPI_LON, EPI_LAT)
    h = HALF_KM * 1000.0
    xs = np.arange(ex - h, ex + h, POST_M)
    ys = np.arange(ey + h, ey - h, -POST_M)
    return ex, ey, xs, ys

def regrid(arr, x_native, y_native, Xt, Yt):
    from scipy.ndimage import map_coordinates
    if x_native[1] < x_native[0]: x_native = x_native[::-1]; arr = arr[:, ::-1]
    if y_native[1] < y_native[0]: y_native = y_native[::-1]; arr = arr[::-1, :]
    dx = x_native[1] - x_native[0]; dy = y_native[1] - y_native[0]
    cols = (Xt - x_native[0]) / dx; rows = (Yt - y_native[0]) / dy
    out = map_coordinates(np.nan_to_num(arr, nan=0.0), [rows, cols], order=1,
                          mode="constant", cval=np.nan)
    nn = map_coordinates((~np.isfinite(arr)).astype("float32"), [rows, cols],
                         order=1, mode="constant", cval=1.0)
    out[nn > 0.01] = np.nan
    return out

# -------------------------------------------------- read one GUNW -> LOS + look vecs
def read_gunw(path, Xt, Yt):
    import h5py
    f = h5py.File(path, "r")
    G = "science/LSAR/GUNW/"
    unw = cohn = xc = yc = None
    def visit(n, o):
        nonlocal unw, cohn, xc, yc
        if hasattr(o, "shape"):
            ln = n.lower()
            if ln.endswith("unwrappedphase") and unw is None: unw = n
            if ln.endswith("coherencemagnitude") and cohn is None: cohn = n
            if ln.endswith("/unwrappedinterferogram/hh/xcoordinates") and xc is None: xc = n
            if ln.endswith("/unwrappedinterferogram/hh/ycoordinates") and yc is None: yc = n
    f.visititems(visit)
    # fall back to any x/y under grids
    if xc is None:
        f.visititems(lambda n, o: None)
        for n in [unw.rsplit("/", 1)[0].rsplit("/", 1)[0] + "/xCoordinates"]:
            if n in f: xc = n
        yc = xc.rsplit("/", 1)[0] + "/yCoordinates"
    x = f[xc][:].astype("float64"); y = f[yc][:].astype("float64")
    phase = f[unw][:].astype("float32")
    coh = f[cohn][:].astype("float32") if cohn else np.ones_like(phase)
    base = unw.rsplit("/", 1)[0]
    # ionosphere correction (L-band split-spectrum screen, same grid as unwrappedPhase)
    if IONO_CORRECT and (base + "/ionospherePhaseScreen") in f:
        iono = f[base + "/ionospherePhaseScreen"][:].astype("float32")
        phase = phase - np.where(np.isfinite(iono), iono, 0.0)
    # unwrapping reliability: connectedComponents==0 = not reliably unwrapped
    cc = f[base + "/connectedComponents"][:] if (base + "/connectedComponents") in f else None
    # wavelength
    wl = 0.2439
    for k in (G + "grids/frequencyA/centerFrequency",):
        if k in f:
            v = float(f[k][()]); wl = 299792458.0 / v if v > 1e6 else v
    K = wl / (4 * np.pi) * 100.0
    los = phase * K                              # cm ; u . d = this (toward-sat convention)
    los = np.where(coh < COH_MIN, np.nan, los)
    if REQUIRE_CC and cc is not None:
        los = np.where(cc > 0, los, np.nan)      # drop pixels with 2pi-ambiguous unwrap
    # look vectors on the coarse radarGrid cube (height layer 0 ~ 0 m)
    rg = G + "metadata/radarGrid/"
    rgx = f[rg + "xCoordinates"][:].astype("float64")
    rgy = f[rg + "yCoordinates"][:].astype("float64")
    lx = f[rg + "losUnitVectorX"][0].astype("float32")
    ly = f[rg + "losUnitVectorY"][0].astype("float32")
    f.close()
    b = regrid(los, x, y, Xt, Yt)
    uE = regrid(lx, rgx, rgy, Xt, Yt)
    uN = regrid(ly, rgx, rgy, Xt, Yt)
    uU = np.sqrt(np.clip(1.0 - uE**2 - uN**2, 0, 1))
    b = ref_to_R(b, Xt, Yt)        # reference every LOS field to the common far-field point R
    return b, uE, uN, uU

def ref_to_R(b, Xt, Yt):
    """Reference a LOS field to the common far-field point R (median of a 5x5 window at R), so
    the ascending and descending inputs - and hence the E/U decomposition - share one datum."""
    from pyproj import Transformer
    rxc, ryc = Transformer.from_crs(4326, UTM, always_xy=True).transform(R_LON, R_LAT)
    xs = Xt[0, :]; ys = Yt[:, 0]
    ix = int(np.argmin(np.abs(xs - rxc))); iy = int(np.argmin(np.abs(ys - ryc)))
    w = b[max(0, iy - 2):iy + 3, max(0, ix - 2):ix + 3]
    r = np.nanmedian(w)
    return b - (r if np.isfinite(r) else np.nanmedian(b))

def read_mosaic(globpat, Xt, Yt):
    files = sorted(glob.glob(globpat))
    if not files:
        return None
    bs, uEs, uNs, uUs = [], [], [], []
    for p in files:
        print("   +", os.path.basename(p))
        b, uE, uN, uU = read_gunw(p, Xt, Yt)
        bs.append(b); uEs.append(uE); uNs.append(uN); uUs.append(uU)
    stack = lambda L: np.nanmean(np.dstack(L), axis=2)
    return stack(bs), stack(uEs), stack(uNs), stack(uUs)

# -------------------------------------------------- 2.5-D solve (East, Up; drop North)
def decompose(asc, desc):
    bA, uEa, _, uUa = asc
    bD, uEd, _, uUd = desc
    det = uEa * uUd - uUa * uEd
    bad = ~np.isfinite(bA) | ~np.isfinite(bD) | (np.abs(det) < DET_MIN)
    det = np.where(bad, np.nan, det)
    East = (uUd * bA - uUa * bD) / det
    Up = (-uEd * bA + uEa * bD) / det
    return East, Up

# -------------------------------------------------- main
def main():
    os.makedirs(FIGDIR, exist_ok=True)
    ex, ey, xs, ys = target_grid()
    Xt, Yt = np.meshgrid(xs, ys)
    dfile = sorted(glob.glob(DESC_GLOB))
    if not dfile:
        raise SystemExit("descending GUNW not found")
    print("[D] descending:", os.path.basename(dfile[0]))
    desc = read_gunw(dfile[0], Xt, Yt)
    print("[A] ascending (mosaic):")
    asc = read_mosaic(ASC_GLOB, Xt, Yt)
    if asc is None:
        raise SystemExit("ascending GUNW not found in data/nisar_asc/ (download first)")

    East, Up = decompose(asc, desc)
    both = np.isfinite(East)
    stats = {
        "post_m": POST_M, "det_min": DET_MIN,
        "n_solved_px": int(both.sum()),
        "East_cm_p2_50_98": [float(v) for v in np.nanpercentile(East, [2, 50, 98])],
        "Up_cm_p2_50_98": [float(v) for v in np.nanpercentile(Up, [2, 50, 98])],
        "East_absmax_cm": float(np.nanpercentile(np.abs(East), 99)),
        "Up_absmax_cm": float(np.nanpercentile(np.abs(Up), 99)),
    }
    json.dump(stats, open(os.path.join(DATADIR, "nisar_3d_stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # figure
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext = [-HALF_KM, HALF_KM, -HALF_KM, HALF_KM]
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 11), dpi=160)

    def panel(a, arr, title, cmap, cb, vmax=None):
        v = vmax or np.nanpercentile(np.abs(arr), 98)
        im = a.imshow(arr, extent=ext, origin="upper", cmap=cmap, vmin=-v, vmax=v)
        a.plot(0, 0, "*", ms=15, mfc="#fd0", mec="k", mew=1.2)
        a.set_title(title); fig.colorbar(im, ax=a, shrink=0.82, label=cb)
        a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")

    panel(ax[0, 0], desc[0], "Descending LOS (input)", "RdBu_r", "LOS u·d (cm)")
    panel(ax[0, 1], asc[0], "Ascending LOS (input, mosaic)", "RdBu_r", "LOS u·d (cm)")
    panel(ax[1, 0], East, "East displacement", "RdBu_r", "East (cm)  [+ = eastward]")
    panel(ax[1, 1], Up, "Vertical displacement", "RdBu_r", "Up (cm)  [+ = uplift]")
    fig.suptitle("NISAR 2.5-D decomposition - 2026 Mw 7.7 Azuero-Sona earthquake\n"
                 "ascending (path 76, 10-05/10-17) + descending (path 141, 09-27/10-09) L-band",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIGDIR, "fig_nisar_3d.png")
    fig.savefig(out, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)
    print("wrote", os.path.join(DATADIR, "nisar_3d_stats.json"))

if __name__ == "__main__":
    main()
