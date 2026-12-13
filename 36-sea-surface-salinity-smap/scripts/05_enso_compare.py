#!/usr/bin/env python
"""
El Nino vs La Nina sea surface salinity over the tropical Pacific.

Shows the fresh western-Pacific warm pool and its eastern salinity front
sliding EAST during El Nino (2015-16) and contracting WEST during La Nina
(2020-21) -- the observational picture of the warm-pool / barrier-layer
mechanism in the ENSO cycle.

Outputs:
  output/enso_salinity_comparison.png   (2x2 static: absolute SSS + anomaly)
  frames_enso/frame_####.png            (cross-fade animation; front slides)

Data: SMAP JPL CAP L3 monthly SSS (data/raw_YYYY-MM.nc) + climatology sss_clim.nc
"""
import os
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import pathlib
import numpy as np
import xarray as xr
from scipy import ndimage
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
import cartopy.crs as ccrs
import cartopy.feature as cfeature

ROOT   = pathlib.Path(__file__).resolve().parents[1]
DATA   = ROOT / "data"
OUT    = ROOT / "output"; OUT.mkdir(exist_ok=True)
FR     = ROOT / "frames_enso"; FR.mkdir(exist_ok=True)

# ENSO peak composites (DJF = mature phase)
EL_NINO = ["2015-12", "2016-01", "2016-02"]     # "Godzilla" El Nino, ONI ~ +2.5
LA_NINA = ["2020-12", "2021-01", "2021-02"]     # La Nina, ONI ~ -1.0

EXTENT  = [120, 290, -25, 25]        # tropical Pacific, 120E -> 70W (across dateline)
FRONT   = 34.8                       # PSU isohaline marking the warm-pool eastern edge
SSS_MIN, SSS_MAX = 33.0, 36.0        # absolute scale (tropical Pacific)
AN_LIM  = 1.2                        # anomaly scale +/- PSU

# haline-style ramp (fresh dark -> salty pale), matches the main globe piece
_HAL = [(0.00,"#2b1a52"),(0.16,"#243a93"),(0.36,"#1f6fae"),(0.54,"#1f9f9b"),
        (0.72,"#5cbf6a"),(0.88,"#c3dd4a"),(1.00,"#f7f4b0")]
HALINE = LinearSegmentedColormap.from_list("haline_sss", _HAL, N=512)
# diverging anomaly: fresh (blue) <-> salty (red)
_ANO = [(0.00,"#2166ac"),(0.25,"#67a9cf"),(0.5,"#f7f7f7"),(0.75,"#ef8a62"),(1.00,"#b2182b")]
ANOM = LinearSegmentedColormap.from_list("sss_anom", _ANO, N=512)

def fill_small(a, iters=4):
    """Light neighbour-fill of SMAP no-data speckle near islands (lon periodic)."""
    a = a.copy()
    for _ in range(iters):
        nan = np.isnan(a)
        if not nan.any():
            break
        filled = np.where(nan, 0.0, a)
        valid  = (~nan).astype(np.float32)
        num = ndimage.uniform_filter(filled, 3, mode=("nearest", "wrap"))
        den = ndimage.uniform_filter(valid,  3, mode=("nearest", "wrap"))
        with np.errstate(invalid="ignore", divide="ignore"):
            avg = num / den
        take = nan & (den > 0)
        a[take] = avg[take]
    return a

def load_composite(months):
    arrs = []
    for m in months:
        f = DATA / f"raw_{m}.nc"
        ds = xr.open_dataset(f)
        v = ds["smap_sss"]
        if "time" in v.dims: v = v.isel(time=0, drop=True)
        la = "latitude" if "latitude" in v.dims else "lat"
        lo = "longitude" if "longitude" in v.dims else "lon"
        v = v.rename({la: "lat", lo: "lon"})
        arrs.append(v)
        ds.close()
    stack = xr.concat(arrs, dim="t")
    comp = stack.mean("t", skipna=True)
    if comp["lat"].values[0] < comp["lat"].values[-1]:
        comp = comp.isel(lat=slice(None, None, -1))
    return comp

def clim_djf():
    ds = xr.open_dataset(DATA / "sss_clim.nc")
    c = ds["smap_sss"].sel(month=[12, 1, 2]).mean("month")
    if c["lat"].values[0] < c["lat"].values[-1]:
        c = c.isel(lat=slice(None, None, -1))
    ds.close()
    return c

def setup_ax(ax):
    ax.set_extent(EXTENT, crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor="#2a2a2e", zorder=3)
    ax.coastlines("50m", linewidth=0.4, color="#888", zorder=4)
    gl = ax.gridlines(draw_labels=False, xlocs=range(-180,181,30),
                      ylocs=range(-40,41,10), linewidth=0.3, color="white", alpha=0.15)

def draw_field(ax, lon, lat, field, cmap, norm, front=True):
    ax.imshow(np.ma.masked_invalid(field), origin="upper",
              extent=[lon.min(), lon.max(), lat.min(), lat.max()],
              transform=ccrs.PlateCarree(), cmap=cmap, norm=norm,
              interpolation="bilinear", zorder=1)
    if front:
        ax.contour(lon, lat, field, levels=[FRONT], colors="#ff39c0",
                   linewidths=1.6, transform=ccrs.PlateCarree(), zorder=2)

def main():
    en = load_composite(EL_NINO); ln = load_composite(LA_NINA); cd = clim_djf()
    lon = en["lon"].values; lat = en["lat"].values
    EN = fill_small(en.values); LN = fill_small(ln.values); CD = cd.values
    ENa = EN - CD; LNa = LN - CD
    proj = ccrs.PlateCarree(central_longitude=180)
    nabs = Normalize(SSS_MIN, SSS_MAX)
    nano = TwoSlopeNorm(vcenter=0, vmin=-AN_LIM, vmax=AN_LIM)

    # ---------------- static 2x2 comparison ----------------
    fig = plt.figure(figsize=(18, 10), dpi=110)
    fig.patch.set_facecolor("black")
    specs = [("El Niño  (DJF 2015–16,  Niño3.4 ≈ +2.5)", EN, 0),
             ("La Niña  (DJF 2020–21,  Niño3.4 ≈ −1.0)", LN, 1),
             ("El Niño salinity anomaly", ENa, 2),
             ("La Niña salinity anomaly", LNa, 3)]
    for title, fld, idx in specs:
        ax = fig.add_subplot(2, 2, idx+1, projection=proj)
        setup_ax(ax)
        if idx < 2:
            draw_field(ax, lon, lat, fld, HALINE, nabs, front=True)
        else:
            draw_field(ax, lon, lat, fld, ANOM, nano, front=False)
        ax.set_title(title, color="white", fontsize=13, pad=6)
    fig.suptitle("Sea Surface Salinity across the ENSO cycle — tropical Pacific",
                 color="white", fontsize=20, weight="bold", y=0.975)
    fig.text(0.5, 0.925,
             "NASA Soil Moisture Active Passive (SMAP)  ·  magenta line = 34.8 PSU warm-pool salinity front",
             ha="center", color="#cfe", fontsize=11)
    # colorbars
    cax1 = fig.add_axes([0.13, 0.115, 0.33, 0.014])
    cb1 = mpl.colorbar.ColorbarBase(cax1, cmap=HALINE, norm=nabs, orientation="horizontal")
    cb1.set_label("sea surface salinity (PSU)", color="white", fontsize=9)
    cb1.ax.xaxis.set_tick_params(color="white"); plt.setp(cb1.ax.get_xticklabels(), color="white", fontsize=8)
    cax2 = fig.add_axes([0.55, 0.115, 0.33, 0.014])
    cb2 = mpl.colorbar.ColorbarBase(cax2, cmap=ANOM, norm=nano, orientation="horizontal")
    cb2.set_label("salinity anomaly vs 2016–2023 climatology (PSU)", color="white", fontsize=9)
    cb2.ax.xaxis.set_tick_params(color="white"); plt.setp(cb2.ax.get_xticklabels(), color="white", fontsize=8)
    # explanatory caption (two clear lines, below the colorbars)
    fig.text(0.5, 0.045,
             "El Niño: westerly wind bursts push the fresh warm pool EAST — the 34.8 PSU front slides toward the central Pacific and the east freshens (blue anomaly).",
             ha="center", color="#cfe", fontsize=11)
    fig.text(0.5, 0.020,
             "La Niña: strong trade winds hold the fresh pool WEST — the central and eastern Pacific turn saltier (red anomaly).",
             ha="center", color="#cfe", fontsize=11)
    fig.subplots_adjust(left=0.03, right=0.985, top=0.9, bottom=0.18, wspace=0.06, hspace=0.12)
    fig.savefig(OUT / "enso_salinity_comparison.png", facecolor="black")
    plt.close(fig)
    print("wrote output/enso_salinity_comparison.png", flush=True)

    # ---------------- cross-fade animation (front slides) ----------------
    N_HALF = 70; HOLD = 18
    ts = (list(np.zeros(HOLD)) + list(np.linspace(0,1,N_HALF)) +
          list(np.ones(HOLD)) + list(np.linspace(1,0,N_HALF)))
    for i, t in enumerate(ts):
        fld = (1-t)*EN + t*LN
        fig = plt.figure(figsize=(16, 6.6), dpi=110)
        fig.patch.set_facecolor("black")
        ax = fig.add_axes([0.02, 0.135, 0.96, 0.69], projection=proj)
        setup_ax(ax)
        draw_field(ax, lon, lat, fld, HALINE, nabs, front=True)
        phase = "El Niño  (DJF 2015–16)" if t < 0.5 else "La Niña  (DJF 2020–21)"
        fig.text(0.5, 0.95, "The warm-pool salinity front sliding across the Pacific",
                 ha="center", color="white", fontsize=18, weight="bold")
        fig.text(0.5, 0.905, "NASA SMAP sea surface salinity  ·  magenta = 34.8 PSU front",
                 ha="center", color="#cfe", fontsize=10)
        fig.text(0.5, 0.855, phase, ha="center", color="white", fontsize=15, weight="bold")
        # colorbar + east/west hint (below the map, clear of each other)
        cax = fig.add_axes([0.37, 0.085, 0.26, 0.02])
        cb = mpl.colorbar.ColorbarBase(cax, cmap=HALINE, norm=nabs, orientation="horizontal")
        cb.set_ticks([33, 34, 35, 36])
        plt.setp(cb.ax.get_xticklabels(), color="white", fontsize=7)
        fig.text(0.5, 0.03, "sea surface salinity (PSU)   ·   fresh warm pool shifts EAST (El Niño)  ↔  contracts WEST (La Niña)",
                 ha="center", color="#9ab", fontsize=9)
        fig.savefig(FR / f"frame_{i:04d}.png", facecolor="black")
        plt.close(fig)
        if i % 20 == 0: print(f"  anim frame {i}/{len(ts)}", flush=True)
    print(f"wrote {len(ts)} animation frames -> {FR}", flush=True)

if __name__ == "__main__":
    main()
