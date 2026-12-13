#!/usr/bin/env python3
"""The GRSL centerpiece: NISAR L-band vs Sentinel-1 C-band for the Mw 7.7
Azuero-Sona earthquake, on a common grid around the epicenter.

Two axes of the L-band advantage:
  (1) COHERENCE   - L-band keeps coherence in wet tropical forest where C-band
                    decorrelates. Maps + radial coherence profile + near-fault stats.
  (2) FRINGE-RATE - near a Mw 7.7 fault the LOS gradient is so steep that C-band
                    phase aliases (exceeds 0.5 cycle/pixel, the unwrapping Nyquist
                    limit) even where it stays coherent, while L-band's ~4.4x longer
                    wavelength recovers it. This panel is a *prediction* from the
                    L-band-recovered field and needs no C-band data, so it renders now.

Inputs
  L-band : the coseismic NISAR GUNW in data/  (09-27 / 10-09 pair; unwrappedPhase +
           coherenceMagnitude, HH). Found automatically.
  C-band : HyP3 output in data/s1_hyp3/panama_cband_desc_p113/ (*_corr.tif,
           *_los_disp.tif) - the real descending path-113 10-05/10-17 coseismic pair
           that images the epicenter. OPTIONAL - if absent, C-band map panels show a
           placeholder and only the coherence/LOS/fringe-rate L-band panels render.

Output
  figures/fig_L_vs_C.png            the multi-panel comparison figure
  data/L_vs_C_stats.json            the quantitative numbers for the Letter

Run:  python3 scripts/compare_L_vs_C.py
"""
import os, glob, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATADIR = os.path.join(ROOT, "data")
FIGDIR = os.path.join(ROOT, "figures")
CBAND_DIR = os.path.join(DATADIR, "s1_hyp3", "panama_cband_desc_p113")

EPI_LON, EPI_LAT = -80.757, 7.607          # USGS Mw 7.7 mainshock
R_LON, R_LAT = -80.9014, 7.2973             # STABLE far-field reference R (37.8 km SSW;
                                            # coh 0.74 L / 0.83 C; LOS gradient 0.11 cm/px,
                                            # scatter 0.1 cm) - the common zero for ALL figs
P_LON, P_LAT = -80.88, 7.42                 # near-fault target point (SW lobe), tracked by
                                            # the time-series; NOT the reference anymore
UTM = 32617                                 # WGS84 / UTM 17N (NISAR product CRS)
HALF_KM = 55.0                              # crop half-width
POST_M = 40.0                               # common-grid posting (m)
NEAR_KM = 25.0                              # near-fault zone radius
COH_THRESH = 0.3                            # coherent-pixel threshold

# NISAR pixel offsets (GOFF) - the near-fault range displacement without the phase
# unwrapping limit; used to drive the fringe-rate panel with a realistic gradient.
GOFF_GLOB = os.path.join(DATADIR, "nisar_goff", "NISAR_L2_*GOFF_031_141_D_085*2000*20260927*20261009*.h5")
GOFF_SNR = 25.0                             # correlation-peak SNR mask for offsets
GOFF_SMOOTH_M = 400.0                       # nan-aware box smoothing of offsets (m)

LAMBDA_L = 0.2439                           # NISAR L-band wavelength (m)
LAMBDA_C = 0.0555                           # Sentinel-1 C-band wavelength (m)
HALF_FRINGE_L_CM = LAMBDA_L / 2 * 100       # cm of LOS per fringe, L-band (12.2)
HALF_FRINGE_C_CM = LAMBDA_C / 2 * 100       # cm of LOS per fringe, C-band (2.77)

# -------------------------------------------------- common target grid (UTM metres)
def target_grid():
    from pyproj import Transformer
    ex, ey = Transformer.from_crs(4326, UTM, always_xy=True).transform(EPI_LON, EPI_LAT)
    h = HALF_KM * 1000.0
    xs = np.arange(ex - h, ex + h, POST_M)
    ys = np.arange(ey + h, ey - h, -POST_M)          # descending (origin upper)
    return ex, ey, xs, ys

def regrid_regular(arr, x_native, y_native, Xt, Yt):
    """Bilinear-sample a regular (y,x) grid at target UTM coords Xt,Yt (2-D)."""
    from scipy.ndimage import map_coordinates
    dx = x_native[1] - x_native[0]; dy = y_native[1] - y_native[0]
    cols = (Xt - x_native[0]) / dx
    rows = (Yt - y_native[0]) / dy
    out = map_coordinates(np.nan_to_num(arr, nan=0.0), [rows, cols], order=1,
                          mode="constant", cval=np.nan)
    # propagate NaNs where the source was NaN
    nanmask = map_coordinates((~np.isfinite(arr)).astype("float32"), [rows, cols],
                              order=1, mode="constant", cval=1.0)
    out[nanmask > 0.01] = np.nan
    return out

# -------------------------------------------------- read NISAR L-band coseismic pair
def find_nisar():
    pats = glob.glob(os.path.join(DATADIR, "NISAR_L2_*GUNW_031_141_D_085*2000*20260927*20261009*.h5"))
    if not pats:
        pats = [p for p in glob.glob(os.path.join(DATADIR, "NISAR_L2_*GUNW*.h5"))
                if "20260927" in p and "20261009" in p]
    if not pats:
        raise SystemExit("coseismic NISAR GUNW (09-27/10-09) not found in data/")
    return sorted(pats)[0]

def read_nisar(Xt, Yt):
    import h5py
    path = find_nisar()
    print("[L] reading", os.path.basename(path))
    f = h5py.File(path, "r")
    unw = coh = xc = yc = None
    def visit(n, o):
        nonlocal unw, coh, xc, yc
        if hasattr(o, "shape"):
            ln = n.lower()
            if ln.endswith("unwrappedphase") and unw is None: unw = n
            if ln.endswith("coherencemagnitude") and coh is None: coh = n
            if ln.endswith("xcoordinates") and xc is None: xc = n
            if ln.endswith("ycoordinates") and yc is None: yc = n
    f.visititems(visit)
    x = f[xc][:].astype("float64"); y = f[yc][:].astype("float64")
    phase = f[unw][:].astype("float32")
    coharr = f[coh][:].astype("float32") if coh else np.ones_like(phase)
    f.close()
    los = -phase * LAMBDA_L / (4 * np.pi) * 100.0        # radians -> cm LOS
    los = np.where(coharr < 0.2, np.nan, los)
    # ensure ascending native coords for the sampler
    if x[1] < x[0]: x = x[::-1]; los = los[:, ::-1]; coharr = coharr[:, ::-1]
    if y[1] < y[0]: y = y[::-1]; los = los[::-1, :]; coharr = coharr[::-1, :]
    L_los = regrid_regular(los, x, y, Xt, Yt)
    L_coh = regrid_regular(coharr, x, y, Xt, Yt)
    return L_los, L_coh          # referencing deferred to main() -> common point P

# -------------------------------------------------- read HyP3 C-band (optional)
def read_cband(ex, ey, xs, ys):
    coh_tif = (glob.glob(os.path.join(CBAND_DIR, "**", "*_corr.tif"), recursive=True) or [None])[0]
    los_tif = (glob.glob(os.path.join(CBAND_DIR, "**", "*_los_displacement.tif"), recursive=True)
               or glob.glob(os.path.join(CBAND_DIR, "**", "*_los_disp.tif"), recursive=True) or [None])[0]
    if not coh_tif:
        print("[C] no HyP3 C-band product yet (run process_cband.py) - C panels pending")
        return None, None
    import rasterio
    from rasterio.warp import reproject, Resampling
    from rasterio.transform import from_origin
    dst_tr = from_origin(xs[0] - POST_M / 2, ys[0] + POST_M / 2, POST_M, POST_M)
    shape = (len(ys), len(xs))
    def warp(tif, scale=1.0):
        with rasterio.open(tif) as ds:
            src = ds.read(1).astype("float32")
            dst = np.full(shape, np.nan, "float32")
            reproject(src, dst, src_transform=ds.transform, src_crs=ds.crs,
                      dst_transform=dst_tr, dst_crs="EPSG:%d" % UTM,
                      src_nodata=0, dst_nodata=np.nan, resampling=Resampling.bilinear)
        return dst * scale
    print("[C] reading", os.path.basename(coh_tif))
    C_coh = warp(coh_tif)
    C_los = warp(los_tif, 100.0) if los_tif else None       # m -> cm
    return C_coh, C_los          # referencing deferred to main() -> common point P

# -------------------------------------------------- NISAR pixel offsets (GOFF)
def read_goff(Xt, Yt):
    """Near-fault slant-range (LOS-like) displacement in cm on the common grid,
    from NISAR pixel offsets: SNR-masked, plane-detrended (removes the orbital/iono
    ramp), nan-aware box-smoothed to suppress offset noise. Returns None if absent.

    Pixel offsets measure the FULL near-fault displacement by amplitude correlation,
    so they resolve the steep gradient that phase unwrapping smooths or masks - the
    realistic input for the fringe-rate panel."""
    from scipy.ndimage import uniform_filter
    import h5py
    hits = glob.glob(GOFF_GLOB)
    if not hits:
        print("[O] no NISAR GOFF pixel-offset file - fringe-rate falls back to L2 phase")
        return None
    path = sorted(hits)[0]
    print("[O] reading pixel offsets", os.path.basename(path))
    f = h5py.File(path, "r")
    b = "science/LSAR/GOFF/grids/frequencyA/pixelOffsets/HH/layer1/"
    sr = f[b + "slantRangeOffset"][:].astype("float32")      # metres
    snr = f[b + "snr"][:].astype("float32")
    x = f[b + "xCoordinates"][:].astype("float64")
    y = f[b + "yCoordinates"][:].astype("float64")
    f.close()
    mask = (snr > GOFF_SNR) & np.isfinite(sr)
    # plane-detrend to remove the large bulk/orbital range offset (~8 m)
    ex = np.mean(x); ey = np.mean(y)
    XX, YY = np.meshgrid(x - ex, y - ey)
    A = np.c_[XX[mask], YY[mask], np.ones(mask.sum())]
    c, *_ = np.linalg.lstsq(A, sr[mask], rcond=None)
    res = (sr - (c[0] * XX + c[1] * YY + c[2])) * 100.0      # cm, relative
    res = np.clip(res, -600, 600)
    # nan-aware box smoothing (normalized convolution) to beat down offset noise
    native = abs(x[1] - x[0])
    k = max(3, int(round(GOFF_SMOOTH_M / native)) | 1)
    w = mask.astype("float32")
    num = uniform_filter(np.where(mask, res, 0.0), size=k)
    den = uniform_filter(w, size=k)
    smooth = np.where(den > 0.25, num / np.maximum(den, 1e-6), np.nan)
    # ascending coords for the sampler, then regrid to the common grid
    if x[1] < x[0]: x = x[::-1]; smooth = smooth[:, ::-1]
    if y[1] < y[0]: y = y[::-1]; smooth = smooth[::-1, :]
    O_los = regrid_regular(smooth, x, y, Xt, Yt)
    O_los = O_los - np.nanmedian(O_los)
    return O_los

# -------------------------------------------------- fringe-rate / aliasing prediction
def fringe_rate(field):
    """Local LOS gradient (cm per pixel of POST_M) -> cycles/pixel at each wavelength.
    Aliasing (standard unwrapping fails) where cycles/pixel >= 0.5. `field` is the
    LOS-equivalent displacement in cm on the common grid (pixel-offset or L2 phase)."""
    gy, gx = np.gradient(field, 1.0)               # cm per pixel (pixel = POST_M)
    grad_cm_per_px = np.hypot(gx, gy)
    cyc_L = grad_cm_per_px / HALF_FRINGE_L_CM       # cycles per pixel, L-band
    cyc_C = grad_cm_per_px / HALF_FRINGE_C_CM       # cycles per pixel, C-band
    return grad_cm_per_px, cyc_L, cyc_C

# -------------------------------------------------- stats
def near_mask(shape):
    yy, xx = np.indices(shape)
    cy, cx = (shape[0] - 1) / 2.0, (shape[1] - 1) / 2.0
    d = np.hypot((yy - cy) * POST_M, (xx - cx) * POST_M) / 1000.0
    return d <= NEAR_KM, d

# -------------------------------------------------- main
def main():
    os.makedirs(FIGDIR, exist_ok=True)
    ex, ey, xs, ys = target_grid()
    Xt, Yt = np.meshgrid(xs, ys)
    L_los, L_coh = read_nisar(Xt, Yt)
    C_coh, C_los = read_cband(ex, ey, xs, ys)
    O_los = read_goff(Xt, Yt)

    # ---- APPLES-TO-APPLES referencing & common footprint -------------------------
    # (1) reference BOTH LOS fields to the SAME stable far-field point R (window median),
    #     so absolute LOS in cm is directly comparable between the sensors and unbiased
    #     by any coseismic motion at the reference.
    # (2) the two tiles do NOT cover the same ground (NISAR = diagonal swath; S1 = full
    #     box), so compute every coherence statistic and the radial profile over the
    #     COMMON footprint only, comparing identical pixels on both sensors.
    from pyproj import Transformer
    rx, ry = Transformer.from_crs(4326, UTM, always_xy=True).transform(R_LON, R_LAT)
    irx = int(np.argmin(np.abs(xs - rx))); iry = int(np.argmin(np.abs(ys - ry)))
    def ref_R(a):
        if a is None:
            return None
        w = a[max(0, iry - 3):iry + 4, max(0, irx - 3):irx + 4]
        r = np.nanmedian(w)
        return a - (r if np.isfinite(r) else 0.0)
    L_los = ref_R(L_los); C_los = ref_R(C_los)
    common = np.isfinite(L_los)
    if C_los is not None:
        common = common & np.isfinite(C_los)
    elif C_coh is not None:
        common = common & np.isfinite(C_coh)

    grad_field = O_los if O_los is not None else L_los
    grad_src = "pixel offsets" if O_los is not None else "L2 unwrapped phase (lower bound)"
    grad, cyc_L, cyc_C = fringe_rate(grad_field)
    nm, dist = near_mask(L_los.shape)
    nmc = nm & common                       # near-fault AND common footprint

    alias_C = (cyc_C >= 0.5) & np.isfinite(L_los)
    alias_L = (cyc_L >= 0.5) & np.isfinite(L_los)
    stats = {
        "near_km": NEAR_KM, "coh_threshold": COH_THRESH, "post_m": POST_M,
        "reference_point_R": [R_LON, R_LAT],
        "target_point_P": [P_LON, P_LAT],
        "note": ("LOS of both sensors referenced to the same stable far-field point R; "
                 "coherence stats and radial profile over the COMMON footprint (identical pixels)."),
        "footprint_px": {"L_only_valid": int(np.isfinite(L_los).sum()),
                         "common": int(common.sum())},
        # headline = apples-to-apples (common footprint)
        "L_coh_nearfault": float(np.nanmean(L_coh[nmc])),
        "L_frac_coherent_nearfault": float(np.nanmean(L_coh[nmc] >= COH_THRESH)),
        # reference: each sensor over its OWN footprint (not directly comparable)
        "L_coh_nearfault_ownfootprint": float(np.nanmean(L_coh[nm])),
        "fringe_rate": {
            "gradient_source": grad_src,
            "C_alias_area_frac_nearfault": float(np.nanmean(alias_C[nmc])),
            "L_alias_area_frac_nearfault": float(np.nanmean(alias_L[nmc])),
            "max_LOS_gradient_cm_per_%dm_px" % int(POST_M): float(np.nanpercentile(grad, 99.5)),
            "half_fringe_L_cm": HALF_FRINGE_L_CM, "half_fringe_C_cm": HALF_FRINGE_C_CM,
        },
    }
    if C_coh is not None:
        stats["C_coh_nearfault"] = float(np.nanmean(C_coh[nmc]))
        stats["C_frac_coherent_nearfault"] = float(np.nanmean(C_coh[nmc] >= COH_THRESH))
        stats["C_coh_nearfault_ownfootprint"] = float(np.nanmean(C_coh[nm]))
        stats["coh_gain_L_minus_C_nearfault"] = stats["L_coh_nearfault"] - stats["C_coh_nearfault"]

    # P position in km-from-epicenter (for the LOS-map marker)
    R_dE, R_dN = (rx - ex) / 1000.0, (ry - ey) / 1000.0           # reference R
    ppx, ppy = Transformer.from_crs(4326, UTM, always_xy=True).transform(P_LON, P_LAT)
    P_dE, P_dN = (ppx - ex) / 1000.0, (ppy - ey) / 1000.0         # near-fault target P
    only_C = alias_C & (~alias_L)

    # ---- render TWO versions, keeping both ---------------------------------------
    #   (A) fig_L_vs_C.png          -> S1 shown over its FULL footprint (original)
    #   (B) fig_L_vs_C_matched.png  -> S1 cropped to EXACTLY the NISAR footprint, so
    #       every panel shows the identical area on both sensors. Stats are already
    #       over the common footprint in both, so the numbers match; only the MAPS
    #       differ (what area is displayed).
    def render(matched):
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        ext = [-HALF_KM, HALF_KM, -HALF_KM, HALF_KM]       # km from epicenter

        def crop(a):                                       # mask to common footprint
            if a is None or not matched:
                return a
            return np.where(common, a, np.nan)
        Lc, Cc = crop(L_coh), crop(C_coh)
        Ll, Cl = crop(L_los), crop(C_los)
        gr = crop(grad); oc = crop(only_C.astype("float32"))

        fig, ax = plt.subplots(2, 3, figsize=(15, 9.8), dpi=160)

        def panel(a, arr, title, cmap, vmin=None, vmax=None, cb=""):
            if arr is None:
                a.text(0.5, 0.5, "C-band pending\n(run process_cband.py)", ha="center",
                       va="center", transform=a.transAxes, fontsize=11, color="#999")
                a.set_title(title); a.set_xlim(ext[:2]); a.set_ylim(ext[2:]); return
            im = a.imshow(arr, extent=ext, origin="upper", cmap=cmap, vmin=vmin, vmax=vmax)
            a.plot(0, 0, "*", ms=15, mfc="#fd0", mec="k", mew=1.2)
            a.set_title(title); fig.colorbar(im, ax=a, shrink=0.82, label=cb)

        tag = "  (matched area)" if matched else ""
        # row 1: coherence L, coherence C, radial coherence profile
        panel(ax[0, 0], Lc, "NISAR L-band coherence" + tag, "magma", 0, 1, "coherence")
        panel(ax[0, 1], Cc, "Sentinel-1 C-band coherence" + tag, "magma", 0, 1, "coherence")
        axp = ax[0, 2]
        rings = np.arange(0, HALF_KM, 5.0)
        def profile(c):                                   # over COMMON footprint only
            return [np.nanmean(c[(dist >= r) & (dist < r + 5) & common]) for r in rings]
        axp.plot(rings + 2.5, profile(L_coh), "-o", color="#c0392b", label="L-band (NISAR)")
        if C_coh is not None:
            axp.plot(rings + 2.5, profile(C_coh), "-s", color="#2c6fbb", label="C-band (S1)")
        axp.axvline(NEAR_KM, ls="--", color="#888"); axp.set_ylim(0, 1)
        axp.set_xlabel("distance from epicenter (km)"); axp.set_ylabel("mean coherence")
        axp.set_title("coherence vs distance\n(common footprint - identical pixels)")
        axp.legend(); axp.grid(alpha=0.3)

        # row 2: LOS L, LOS C (BOTH referenced to the same far-field point R), fringe-rate
        v = np.nanpercentile(np.abs(L_los), 98)
        panel(ax[1, 0], Ll, "NISAR L-band LOS  (ref: R)" + tag, "RdBu_r", -v, v, "LOS (cm)")
        panel(ax[1, 1], Cl, "Sentinel-1 C-band LOS  (ref: R)" + tag, "RdBu_r", -v, v, "LOS (cm)")
        for a in (ax[1, 0], ax[1, 1]):
            a.plot(R_dE, R_dN, "s", ms=11, mfc="#1f9d55", mec="white", mew=1.1, zorder=6)
            a.annotate("R (ref)", (R_dE, R_dN), textcoords="offset points", xytext=(6, 4),
                       fontsize=9, fontweight="bold", color="#1f9d55")
            a.plot(P_dE, P_dN, "^", ms=10, mfc="#8e44ad", mec="white", mew=1.0, zorder=6)
            a.annotate("P", (P_dE, P_dN), textcoords="offset points", xytext=(6, 4),
                       fontsize=9, fontweight="bold", color="#8e44ad")
        axa = ax[1, 2]
        base = axa.imshow(gr, extent=ext, origin="upper", cmap="Greys",
                          vmin=0, vmax=np.nanpercentile(grad, 99))
        axa.imshow(np.where(oc > 0.5, 1.0, np.nan), extent=ext, origin="upper",
                   cmap="autumn", vmin=0, vmax=1, alpha=0.9)
        axa.plot(0, 0, "*", ms=15, mfc="#fd0", mec="k", mew=1.2)
        axa.set_title("fringe-rate limit (grad: %s)%s\n(red = C-band aliases, L-band does not)"
                      % (grad_src, tag))
        fig.colorbar(base, ax=axa, shrink=0.82, label="LOS gradient (cm / %d m px)" % int(POST_M))

        for a in (ax[0, 0], ax[0, 1], ax[1, 0], ax[1, 1], ax[1, 2]):
            a.set_xlabel("E of epicenter (km)"); a.set_ylabel("N of epicenter (km)")
        sup = ("NISAR L-band vs Sentinel-1 C-band - 2026 Mw 7.7 Azuero-Sona earthquake"
               + ("\n(Sentinel-1 cropped to EXACTLY the NISAR footprint - identical area)"
                  if matched else ""))
        fig.suptitle(sup, fontsize=15, fontweight="bold")
        fig.tight_layout(rect=[0, 0, 1, 0.97])
        name = "fig_L_vs_C_matched.png" if matched else "fig_L_vs_C.png"
        out = os.path.join(FIGDIR, name)
        fig.savefig(out, bbox_inches="tight"); plt.close(fig)
        print("wrote", out)

    render(matched=False)                      # (A) original full-extent S1 - kept
    render(matched=True)                       # (B) S1 cropped to NISAR footprint - new

    # stats JSON: write both a base copy and a matched-labelled copy (same numbers,
    # since stats were always over the common footprint)
    json.dump(stats, open(os.path.join(DATADIR, "L_vs_C_stats.json"), "w"), indent=2)
    stats_m = dict(stats)
    stats_m["note"] = ("MATCHED-AREA run: Sentinel-1 cropped to exactly the NISAR "
                       "footprint; all panels + stats over identical pixels; LOS of both "
                       "sensors referenced to the same far-field point R.")
    json.dump(stats_m, open(os.path.join(DATADIR, "L_vs_C_stats_matched.json"), "w"), indent=2)
    print("wrote", os.path.join(DATADIR, "L_vs_C_stats.json"))
    print("wrote", os.path.join(DATADIR, "L_vs_C_stats_matched.json"))
    print(json.dumps(stats, indent=2))

if __name__ == "__main__":
    main()
