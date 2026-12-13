#!/usr/bin/env python
"""
A Global View of Seasonal Ocean Chlorophyll
-------------------------------------------
Ocean-color analog of the NASA-SVS seasonal NDVI globe. Fades between the 12
monthly-climatology maps of MODIS-Aqua chlorophyll-a concentration while the
globe rotates once, so the seasonal pulse of phytoplankton blooms is visible
sweeping hemisphere to hemisphere.

Data: MODISA_L3m_CHL v2022.0 monthly climatology (MC), chlor_a, 9 km.
"""
import os
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")   # macOS/conda OpenMP clash
os.environ.setdefault("OMP_NUM_THREADS", "1")
import pathlib, glob, re
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# ----------------------------------------------------------------- CONFIG
ROOT   = pathlib.Path(__file__).resolve().parents[1]
DATA   = ROOT / "data"
FRAMES = ROOT / "frames"
FRAMES.mkdir(exist_ok=True)

STRIDE        = 2          # 9km -> ~18km for texture speed (4320x2160 -> 2160x1080)
FRAMES_PER_MO = 20         # days-per-month fade resolution
FIG_W, FIG_H  = 1920, 1080
DPI           = 100
CHL_MIN, CHL_MAX = 0.02, 20.0   # mg m^-3, log-scaled
START_MONTH   = 8          # index 0=Jan; 8 = September (match NDVI "begins late Sep")
ROTATE_DEG    = 360        # one full rotation across the whole clip
LON0          = -40        # starting central longitude (Atlantic bloom face)

MONTHS = ["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"]

# ------------------------------------------------- ocean-color colormap
# deep navy -> blue -> cyan -> green -> yellow -> orange -> red (NASA OBPG style)
_OC = [
    (0.00, "#1b0f3b"), (0.10, "#1f2d8f"), (0.25, "#2166d8"),
    (0.40, "#1fb6d6"), (0.55, "#36c96a"), (0.70, "#c8e14a"),
    (0.84, "#f6a21e"), (0.94, "#e9521a"), (1.00, "#9e1a1a"),
]
OCEAN_CMAP = LinearSegmentedColormap.from_list(
    "obpg_chl", [(p, c) for p, c in _OC], N=512)
LAND_COLOR   = "#2a2a2e"
NODATA_COLOR = "#0a0a16"   # missing ocean (polar winter / persistent cloud)

def load_months():
    """Return (lat, lon, cube[12,nlat,nlon] log10, meta dict)."""
    f = DATA / "chl_clim.nc"
    if not f.exists():
        raise SystemExit("data/chl_clim.nc not found - run 01b_download_erddap.py first")
    ds = xr.open_dataset(f)
    chl = ds["chlor_a"]                            # (month, lat, lon), Jan..Dec
    lat = chl["lat"].values
    lon = chl["lon"].values
    cube = chl.values.astype(np.float32)           # (12, nlat, nlon)
    attrs = {**ds.attrs, **chl.attrs}              # variable attrs win
    meta = {
        "years": attrs.get("clim_years", "?"),
        "statistic": attrs.get("statistic", "monthly mean (climatology)"),
        "sensor": attrs.get("sensor", "MODIS-Aqua"),
    }
    ds.close()
    print(f"  loaded climatology cube {cube.shape}  years={meta['years']}", flush=True)
    logc = np.log10(np.clip(cube, CHL_MIN, CHL_MAX))
    logc[~np.isfinite(cube)] = np.nan
    return lat, lon, logc, meta

def rgba_texture(logframe, norm):
    """Build an RGBA image: colored ocean, transparent elsewhere (land/nodata)."""
    rgba = OCEAN_CMAP(norm(logframe))
    rgba[np.isnan(logframe)] = (0, 0, 0, 0)       # transparent where no data
    return rgba

def main():
    print("loading 12 monthly-climatology files...", flush=True)
    lat, lon, logc, meta = load_months()
    norm = Normalize(vmin=np.log10(CHL_MIN), vmax=np.log10(CHL_MAX))

    # build the day-by-day fade sequence, anchored mid-month (fade completes ~15th)
    order = [(START_MONTH + k) % 12 for k in range(13)]  # wrap back to start
    seq = []   # list of (lon_center, blended_logframe, label_month_idx, frac)
    total = 12 * FRAMES_PER_MO
    for step in range(total):
        mo_pos = step / FRAMES_PER_MO
        a = int(np.floor(mo_pos))
        f = mo_pos - a
        m0, m1 = order[a], order[a + 1]
        blend = (1 - f) * logc[m0] + f * logc[m1]
        # NaN where either side has data keeps coverage; both-NaN stays NaN
        both_nan = np.isnan(logc[m0]) & np.isnan(logc[m1])
        blend = np.where(np.isnan(blend) & ~both_nan,
                         np.nanmean(np.stack([logc[m0], logc[m1]]), axis=0), blend)
        loncen = LON0 - ROTATE_DEG * step / total
        seq.append((loncen, blend, m0 if f < 0.5 else m1, step / total))

    extent = [lon.min(), lon.max(), lat.min(), lat.max()]
    for i, (loncen, blend, mo_idx, prog) in enumerate(seq):
        proj = ccrs.Orthographic(central_longitude=loncen, central_latitude=18)
        fig = plt.figure(figsize=(FIG_W/DPI, FIG_H/DPI), dpi=DPI)
        fig.patch.set_facecolor("black")
        ax = fig.add_axes([0, 0, 1, 1], projection=proj)
        ax.set_global()
        ax.patch.set_facecolor(NODATA_COLOR)
        # globe disk background (ocean nodata / clouds)
        ax.add_feature(cfeature.OCEAN.with_scale("110m"), facecolor=NODATA_COLOR, zorder=0)
        # chlorophyll texture
        tex = rgba_texture(blend, norm)
        ax.imshow(tex, origin="upper", extent=extent, transform=ccrs.PlateCarree(),
                  interpolation="bilinear", zorder=1)
        # land on top
        ax.add_feature(cfeature.LAND.with_scale("110m"), facecolor=LAND_COLOR, zorder=2)
        ax.coastlines("110m", linewidth=0.3, color="#555", zorder=3)
        # lat/long graticule every 30 degrees
        ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=False,
                     xlocs=range(-180, 181, 30), ylocs=range(-90, 91, 30),
                     linewidth=0.3, color="white", alpha=0.18, zorder=4)

        # title + subtitle
        fig.text(0.5, 0.955, "A Global View of Seasonal Ocean Chlorophyll",
                 ha="center", color="white", fontsize=20, weight="bold")
        fig.text(0.5, 0.915,
                 f"{meta['sensor']} chlorophyll-a  ·  climatological MONTHLY MEAN",
                 ha="center", color="white", fontsize=11,
                 bbox=dict(facecolor="black", alpha=0.45, edgecolor="none",
                           boxstyle="round,pad=0.35"))
        # month + what it is + which years it averages (right side block)
        fig.text(0.90, 0.56, MONTHS[mo_idx], ha="center", va="center",
                 color="white", fontsize=30, weight="bold")
        fig.text(0.90, 0.505, "monthly mean", ha="center", va="center",
                 color="#cfe", fontsize=12)
        fig.text(0.90, 0.47, f"average of {meta['years']}", ha="center", va="center",
                 color="#9ab", fontsize=11)
        # coverage / grid note (bottom-right)
        fig.text(0.985, 0.03,
                 "graticule 30° lat/lon  ·  global coverage 90°N–90°S, 180°W–180°E",
                 ha="right", va="bottom", color="#889", fontsize=8.5)

        # colorbar
        cax = fig.add_axes([0.08, 0.06, 0.28, 0.022])
        import matplotlib as mpl
        cb = mpl.colorbar.ColorbarBase(cax, cmap=OCEAN_CMAP, norm=norm,
                                       orientation="horizontal")
        cb.set_ticks([np.log10(x) for x in (0.03, 0.1, 0.3, 1, 3, 10)])
        cax.set_xticklabels(["0.03","0.1","0.3","1","3","10"], color="white", fontsize=8)
        cb.set_label("chlorophyll-a  (milligrams per cubic meter)",
                     color="white", fontsize=9)
        cb.outline.set_edgecolor("#888")

        fig.savefig(FRAMES / f"frame_{i:04d}.png", facecolor="black")
        plt.close(fig)
        if i % 20 == 0:
            print(f"  frame {i}/{total}", flush=True)
    print(f"rendered {total} frames -> {FRAMES}", flush=True)

if __name__ == "__main__":
    main()
