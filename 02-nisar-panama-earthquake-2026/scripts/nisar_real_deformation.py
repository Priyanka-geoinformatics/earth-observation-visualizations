#!/usr/bin/env python3
# =============================================================================
#  REAL coseismic deformation of the 2026 Mw 7.7 Azuero-Sona (Panama) earthquake
#  computed from the actual NISAR L2 GUNW (Geocoded UNWrapped interferogram).
#
#  This is NOT a model. It reads the real satellite interferogram, converts the
#  unwrapped phase to line-of-sight (LOS) displacement in cm, and makes figures.
#
#  DATA (real, verified in the ASF archive):
#    NISAR L2 GUNW  -  descending path 141, frame 85  -  L-band, HH
#    reference 2026-09-27 , secondary 2026-10-09  (spans the 9 Oct mainshock)
#
#  ------------------------------------------------------------------ ONE-TIME SETUP
#  1. Make a FREE NASA Earthdata account:   https://urs.earthdata.nasa.gov/users/new
#  2. Put your login in ~/.netrc  (chmod 600 ~/.netrc):
#         machine urs.earthdata.nasa.gov login YOUR_USER password YOUR_PASS
#     (Claude never needs or sees these - you create this file yourself.)
#  3. Install the libraries (a virtual-env is fine):
#         python3 -m pip install earthaccess h5py pyproj numpy matplotlib scipy
#
#  RUN:   python3 nisar_real_deformation.py
#  OUTPUT: panama_REAL_wrapped.png , panama_REAL_los.png  (in this folder)
# =============================================================================
import os, sys, glob
import numpy as np

OUTDIR   = os.path.dirname(os.path.abspath(__file__))
# 20 m product (use the "_4000_" URL for the lighter 40 m version):
GRANULE  = "NISAR_L2_PR_GUNW_031_141_D_085_032_2000_SH_20260927T235335_20260927T235348_20261009T235335_20261009T235349_P05023_N_P_J_001"
URL      = ("https://nisar.asf.earthdatacloud.nasa.gov/NISAR/NISAR_L2_GUNW_PROVISIONAL_V1/"
            f"{GRANULE}/{GRANULE}.h5")
EPI_LON, EPI_LAT = -80.769, 7.587      # epicenter
R_LON, R_LAT = -80.9014, 7.2973        # stable far-field reference R (common to all figures)
HALF_KM  = 55.0                         # crop half-width around the epicenter
WAVELENGTH_FALLBACK = 0.2385           # NISAR L-band wavelength (m) if not in file

# ----------------------------------------------------------------- 1. download
def download():
    local = os.path.join(OUTDIR, GRANULE + ".h5")
    if os.path.exists(local) and os.path.getsize(local) > 1e8:
        print("[1] already downloaded:", local); return local
    print("[1] downloading real NISAR GUNW (~1.3 GB, one time)...")
    import earthaccess
    earthaccess.login(strategy="netrc")
    s = earthaccess.get_requests_https_session()     # authenticated EDL session
    tmp = local + ".part"
    with s.get(URL, stream=True, allow_redirects=True, timeout=180) as r:
        r.raise_for_status()
        done = 0
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(1 << 22):
                f.write(chunk); done += len(chunk)
                if done % (1 << 26) < (1 << 22):
                    print("   %.2f GB" % (done/1e9), flush=True)
    os.replace(tmp, local)
    print("   saved", local, os.path.getsize(local)/1e9, "GB")
    return local

# ----------------------------------------------- 2. open & auto-discover layers
def read_gunw(path):
    import h5py
    f = h5py.File(path, "r")
    unw = coh = xc = yc = epsg = wl = None
    def visit(name, obj):
        nonlocal unw, coh, xc, yc
        if isinstance(obj, h5py.Dataset):
            n = name.lower()
            if n.endswith("unwrappedphase") and unw is None: unw = name
            if n.endswith("coherencemagnitude") and coh is None: coh = name
            if n.endswith("xcoordinates") and xc is None: xc = name
            if n.endswith("ycoordinates") and yc is None: yc = name
    f.visititems(visit)
    if unw is None:
        print("datasets found:"); f.visititems(lambda n,o: print("  ", n))
        raise SystemExit("Could not locate unwrappedPhase - inspect tree above.")
    print("[2] unwrappedPhase :", unw)
    print("    coherence      :", coh)
    # EPSG + wavelength (search common locations)
    for key in ("science/LSAR/GUNW/metadata/radarGrid/projection",
                "science/LSAR/GUNW/grids/frequencyA/unwrappedInterferogram/projection"):
        if key in f:
            try: epsg = int(f[key][()])
            except Exception: pass
    for key in ("science/LSAR/GUNW/grids/frequencyA/centerFrequency",
                "science/LSAR/identification/wavelength"):
        if key in f:
            v = float(f[key][()])
            wl = (299792458.0 / v) if v > 1e6 else v      # Hz -> m, else already m
    if wl is None: wl = WAVELENGTH_FALLBACK
    if epsg is None: epsg = 4326
    data = dict(unw=f[unw][:].astype("float32"),
                coh=(f[coh][:].astype("float32") if coh else None),
                x=f[xc][:].astype("float64"), y=f[yc][:].astype("float64"),
                epsg=epsg, wl=wl)
    f.close()
    print("    EPSG=%s  wavelength=%.4f m  grid=%s" % (epsg, wl, data["unw"].shape))
    return data

# ----------------------------------------------- 3. LOS cm + crop to epicenter
def to_los_and_crop(d):
    los = -d["unw"] * d["wl"] / (4*np.pi) * 100.0        # radians -> cm (LOS)
    if d["coh"] is not None:
        los = np.where(d["coh"] < 0.2, np.nan, los)       # mask incoherent pixels
    # epicenter in the product CRS
    from pyproj import Transformer
    tr = Transformer.from_crs(4326, d["epsg"], always_xy=True)
    ex, ey = tr.transform(EPI_LON, EPI_LAT)
    # crop box (x in metres if UTM, degrees if 4326)
    if d["epsg"] == 4326:
        half = HALF_KM/111.0
    else:
        half = HALF_KM*1000.0
    xm = (d["x"] >= ex-half) & (d["x"] <= ex+half)
    ym = (d["y"] >= ey-half) & (d["y"] <= ey+half)
    los = los[np.ix_(ym, xm)]; x = d["x"][xm]; y = d["y"][ym]
    # reference to the common far-field point R (5x5-window median) instead of the scene median
    rrx, rry = tr.transform(R_LON, R_LAT)
    irx = int(np.argmin(np.abs(x - rrx))); iry = int(np.argmin(np.abs(y - rry)))
    w = los[max(0, iry - 2):iry + 3, max(0, irx - 2):irx + 3]
    rR = np.nanmedian(w)
    los = los - (rR if np.isfinite(rR) else np.nanmedian(los))   # reference to point R
    print("[3] crop %s  LOS range %.1f .. %.1f cm (ref: R)" % (los.shape, np.nanmin(los), np.nanmax(los)))
    return los, x, y, ex, ey, d["epsg"]

# ----------------------------------------------- 4. figures (wrapped + unwrapped)
STOPS=[(0,0,235,255),(0.14,40,110,250),(0.26,120,70,240),(0.38,225,45,215),(0.5,255,55,95),
       (0.6,255,95,45),(0.72,255,195,0),(0.83,205,250,0),(0.92,40,225,110),(1,0,235,255)]
def cyclic():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("gsi",[(p,(r/255,g/255,b/255)) for p,r,g,b in STOPS],N=512)

def plot(los, x, y, ex, ey, epsg):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ext=[x.min(),x.max(),y.min(),y.max()]
    unit="m" if epsg!=4326 else "deg"
    # wrapped (every 12 cm = one L-band fringe-ish cycle; use half-wavelength ~11.9 cm)
    fringe=11.9
    fig,ax=plt.subplots(figsize=(11,8.5),dpi=160)
    ax.imshow(np.mod(los,fringe)/fringe,extent=ext,origin="upper",cmap=cyclic(),aspect="equal",interpolation="nearest")
    ax.plot(ex,ey,marker="*",ms=20,mfc="#e21b12",mec="white",mew=1.3)
    ax.set_title("REAL NISAR wrapped interferogram - Azuero-Sona Mw 7.7\n"
                 "ref 2026/09/27  sec 2026/10/09  -  L-band  -  1 cycle = %.1f cm LOS"%fringe,fontsize=12)
    ax.set_xlabel("Easting (%s)"%unit); ax.set_ylabel("Northing (%s)"%unit)
    fig.savefig(os.path.join(OUTDIR,"panama_REAL_wrapped.png"),bbox_inches="tight"); plt.close(fig)
    # unwrapped LOS (diverging)
    import numpy as _np
    v=_np.nanpercentile(_np.abs(los),98)
    fig,ax=plt.subplots(figsize=(11,8.5),dpi=160)
    im=ax.imshow(los,extent=ext,origin="upper",cmap="RdBu_r",vmin=-v,vmax=v,aspect="equal",interpolation="nearest")
    ax.plot(ex,ey,marker="*",ms=20,mfc="#111",mec="yellow",mew=1.3)
    cb=fig.colorbar(im,ax=ax,shrink=0.8); cb.set_label("LOS displacement (cm)  [+ away from satellite]")
    ax.set_title("REAL NISAR unwrapped LOS displacement - Azuero-Sona Mw 7.7\n"
                 "ref 2026/09/27  sec 2026/10/09  -  descending path 141",fontsize=12)
    ax.set_xlabel("Easting (%s)"%unit); ax.set_ylabel("Northing (%s)"%unit)
    fig.savefig(os.path.join(OUTDIR,"panama_REAL_los.png"),bbox_inches="tight"); plt.close(fig)
    print("[4] wrote panama_REAL_wrapped.png and panama_REAL_los.png")

if __name__ == "__main__":
    p = download()
    d = read_gunw(p)
    los, x, y, ex, ey, epsg = to_los_and_crop(d)
    plot(los, x, y, ex, ey, epsg)
    print("DONE - real deformation figures written to", OUTDIR)
