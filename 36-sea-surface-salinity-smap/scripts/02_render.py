#!/usr/bin/env python
"""
A Global View of Sea Surface Salinity
-------------------------------------
Rotating-globe companion to the ocean-chlorophyll piece, for SALINITY. Fades
through the 12 monthly-climatology maps of NASA SMAP sea surface salinity while
the globe turns once, so the seasonal pulse of freshwater river plumes -- the
Amazon, the Ganges-Brahmaputra, the Congo -- bleeding into a salty ocean is
visible sweeping hemisphere to hemisphere.

Data: SMAP JPL CAP Level-3 monthly SSS V5 (0.25 deg), PO.DAAC.
"""
import os
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import pathlib
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap, Normalize
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# ----------------------------------------------------------------- CONFIG
ROOT   = pathlib.Path(__file__).resolve().parents[1]
DATA   = ROOT / "data"
FRAMES = ROOT / "frames"
FRAMES.mkdir(exist_ok=True)

FRAMES_PER_MO = 20
FIG_W, FIG_H  = 1920, 1080
DPI           = 100
SSS_MIN, SSS_MAX = 30.0, 37.0      # PSU, linear; fresh plumes pin dark, salty gyres bright
START_MONTH   = 8                  # 0=Jan; 8 = September (post-monsoon Bay of Bengal plume peak)
ROTATE_DEG    = 360
LON0          = -45                # start on the Atlantic / Amazon face
CENTRAL_LAT   = 12                 # lifts both Amazon (~0N) and Ganges mouth (~20N) into view

MONTHS = ["January","February","March","April","May","June",
          "July","August","September","October","November","December"]

# -------------------------------------------- haline-style salinity colormap
# fresh (dark indigo/blue) -> teal -> green -> pale yellow (salty)
_HALINE = [
    (0.00, "#2b1a52"), (0.14, "#243a93"), (0.32, "#1f6fae"),
    (0.52, "#1f9f9b"), (0.70, "#5cbf6a"), (0.86, "#c3dd4a"),
    (1.00, "#f7f4b0"),
]
OCEAN_CMAP   = LinearSegmentedColormap.from_list("haline_sss", _HALINE, N=512)
LAND_COLOR   = "#2a2a2e"
NODATA_COLOR = "#0a0a16"           # ice / persistent no-data ocean

def load_months():
    f = DATA / "sss_clim.nc"
    if not f.exists():
        raise SystemExit("data/sss_clim.nc not found - run 01b_build_clim.py first")
    ds  = xr.open_dataset(f)
    sss = ds["smap_sss"]                       # (month, lat, lon)
    lat = sss["lat"].values
    lon = sss["lon"].values
    cube = sss.values.astype(np.float32)
    attrs = {**ds.attrs, **sss.attrs}
    meta = {
        "years":    attrs.get("clim_years", "?"),
        "sensor":   attrs.get("sensor", "NASA Soil Moisture Active Passive (SMAP)"),
        "product":  attrs.get("product", "SMAP JPL CAP monthly SSS V5"),
    }
    ds.close()
    print(f"  loaded SSS cube {cube.shape}  years={meta['years']}", flush=True)
    return lat, lon, cube, meta

def rgba_texture(frame, norm):
    rgba = OCEAN_CMAP(norm(frame))
    rgba[np.isnan(frame)] = (0, 0, 0, 0)       # transparent where no data
    return rgba

def main():
    print("loading 12 monthly-climatology salinity maps...", flush=True)
    lat, lon, cube, meta = load_months()
    norm = Normalize(vmin=SSS_MIN, vmax=SSS_MAX)

    order = [(START_MONTH + k) % 12 for k in range(13)]
    total = 12 * FRAMES_PER_MO
    seq = []
    for step in range(total):
        mo_pos = step / FRAMES_PER_MO
        a = int(np.floor(mo_pos)); f = mo_pos - a
        m0, m1 = order[a], order[a + 1]
        blend = (1 - f) * cube[m0] + f * cube[m1]
        both_nan = np.isnan(cube[m0]) & np.isnan(cube[m1])
        blend = np.where(np.isnan(blend) & ~both_nan,
                         np.nanmean(np.stack([cube[m0], cube[m1]]), axis=0), blend)
        loncen = LON0 - ROTATE_DEG * step / total
        seq.append((loncen, blend, m0 if f < 0.5 else m1))

    extent = [lon.min(), lon.max(), lat.min(), lat.max()]
    for i, (loncen, blend, mo_idx) in enumerate(seq):
        proj = ccrs.Orthographic(central_longitude=loncen, central_latitude=CENTRAL_LAT)
        fig = plt.figure(figsize=(FIG_W/DPI, FIG_H/DPI), dpi=DPI)
        fig.patch.set_facecolor("black")
        ax = fig.add_axes([0, 0, 1, 1], projection=proj)
        ax.set_global()
        ax.patch.set_facecolor(NODATA_COLOR)
        ax.add_feature(cfeature.OCEAN.with_scale("110m"), facecolor=NODATA_COLOR, zorder=0)
        tex = rgba_texture(blend, norm)
        ax.imshow(tex, origin="upper", extent=extent, transform=ccrs.PlateCarree(),
                  interpolation="bilinear", zorder=1)
        ax.add_feature(cfeature.LAND.with_scale("110m"), facecolor=LAND_COLOR, zorder=2)
        ax.coastlines("110m", linewidth=0.3, color="#555", zorder=3)
        ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=False,
                     xlocs=range(-180, 181, 30), ylocs=range(-90, 91, 30),
                     linewidth=0.3, color="white", alpha=0.18, zorder=4)

        # title + subtitle
        fig.text(0.5, 0.955, "A Global View of Sea Surface Salinity",
                 ha="center", color="white", fontsize=20, weight="bold")
        fig.text(0.5, 0.915,
                 f"{meta['sensor']}  ·  climatological MONTHLY MEAN salinity",
                 ha="center", color="white", fontsize=11,
                 bbox=dict(facecolor="black", alpha=0.45, edgecolor="none",
                           boxstyle="round,pad=0.35"))
        # plume explainer (top-left)
        fig.text(0.015, 0.845,
                 "dark = fresh river plumes  (Amazon, Ganges–Brahmaputra, Congo)\n"
                 "bright = salty, evaporative subtropical gyres",
                 ha="left", va="top", color="#cfe", fontsize=10, linespacing=1.4)

        # month + statistic + years (right block)
        fig.text(0.90, 0.56, MONTHS[mo_idx], ha="center", va="center",
                 color="white", fontsize=26, weight="bold")
        fig.text(0.90, 0.515, "monthly mean", ha="center", va="center",
                 color="#cfe", fontsize=12)
        fig.text(0.90, 0.48, f"average of {meta['years']}", ha="center", va="center",
                 color="#9ab", fontsize=11)
        # coverage footer
        fig.text(0.985, 0.03,
                 "graticule 30° lat/lon  ·  global coverage 90°N–90°S, 180°W–180°E",
                 ha="right", va="bottom", color="#889", fontsize=8.5)

        # colorbar
        cax = fig.add_axes([0.08, 0.06, 0.28, 0.022])
        cb = mpl.colorbar.ColorbarBase(cax, cmap=OCEAN_CMAP, norm=norm,
                                       orientation="horizontal")
        cb.set_ticks([30, 31, 32, 33, 34, 35, 36, 37])
        cax.set_xticklabels(["30","31","32","33","34","35","36","37"],
                            color="white", fontsize=8)
        cb.set_label("sea surface salinity  (practical salinity units, PSU)",
                     color="white", fontsize=9)
        cb.outline.set_edgecolor("#888")

        fig.savefig(FRAMES / f"frame_{i:04d}.png", facecolor="black")
        plt.close(fig)
        if i % 20 == 0:
            print(f"  frame {i}/{total}", flush=True)
    print(f"rendered {total} frames -> {FRAMES}", flush=True)

if __name__ == "__main__":
    main()
