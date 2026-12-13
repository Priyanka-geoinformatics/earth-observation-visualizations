#!/usr/bin/env python
"""Render one NASA-SVS-style CO2 frame: Mollweide globe, grey shaded relief
underlay, translucent CO2 column-mean (tcco2) overlay, date label + colorbar.

Usage:
    python render_frame.py --nc data/test_unz/data_sfc.nc --out frames/test.png
"""
import argparse
import os
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import cartopy.crs as ccrs
from PIL import Image

import sys
sys.path.insert(0, os.path.dirname(__file__))
from co2_colormap import co2_cmap

VMIN, VMAX = 415.0, 432.0
BASEMAP = os.path.join(os.path.dirname(__file__), "..", "assets", "basemap",
                       "GRAY_50M_SR_OB.tif")

# Background + label colours per theme. "dark" = NASA-SVS space look (default);
# "light" = white background with dark text, for slides/print.
THEMES = {
    "dark":  {"bg": "black", "fg": "white", "limb": (0.35, 0.40, 0.40),
              "cb_outline": (0.50, 0.50, 0.50)},
    "light": {"bg": "white", "fg": "black", "limb": (0.35, 0.35, 0.35),
              "cb_outline": (0.35, 0.35, 0.35)},
}


def load_basemap(max_w=5400):
    Image.MAX_IMAGE_PIXELS = None
    img = Image.open(BASEMAP).convert("RGB")
    if img.width > max_w:
        h = int(img.height * max_w / img.width)
        img = img.resize((max_w, h), Image.BILINEAR)
    arr = np.asarray(img).astype(np.float32) / 255.0
    # Brighten the grey earth and tint it slightly green-grey to match the NASA
    # base; keep land relief bright enough to read through the CO2 wash.
    tint = np.array([0.82, 0.88, 0.82])
    arr = 0.42 + 0.58 * arr  # lift mid/low so continents show through overlay
    arr = np.clip(arr * tint, 0, 1)
    return arr


def prep_dataarray(da, stride=2):
    """Roll longitude to -180..180, sort, and stride. Returns (field, lons, lats)."""
    lon = da["longitude"].values
    if lon.max() > 180:
        da = da.assign_coords(longitude=(((lon + 180) % 360) - 180)).sortby("longitude")
    da = da.isel(latitude=slice(None, None, stride), longitude=slice(None, None, stride))
    return da.values, da["longitude"].values, da["latitude"].values


def render(nc_path, out_path, basemap_arr=None, stride=2, vmin=VMIN, vmax=VMAX,
           date_str=None, theme="dark"):
    ds = xr.open_dataset(nc_path)
    da = ds["tcco2"].squeeze()
    field, lons, lats = prep_dataarray(da, stride)
    if date_str is None:
        vt = np.datetime64(ds["valid_time"].values.ravel()[0], "m")
        date_str = _fmt_date(vt)
    ds.close()
    render_field(field, lons, lats, date_str, out_path, basemap_arr, vmin, vmax,
                 theme)


def render_field(field, lons, lats, date_str, out_path, basemap_arr=None,
                 vmin=VMIN, vmax=VMAX, theme="dark"):
    if basemap_arr is None:
        basemap_arr = load_basemap()
    th = THEMES.get(theme, THEMES["dark"])

    proj = ccrs.Mollweide(central_longitude=0)
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
    fig.patch.set_facecolor(th["bg"])
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0], projection=proj)
    ax.set_global()
    ax.patch.set_facecolor(th["bg"])
    ax.axis("off")

    # grey relief underlay
    ax.imshow(basemap_arr, origin="upper", extent=[-180, 180, -90, 90],
              transform=ccrs.PlateCarree(), interpolation="bilinear", zorder=1)

    # CO2 overlay (translucent so terrain shows through). imshow on the regular
    # global grid avoids cartopy's quadmesh boundary-wrapping (shapely 2.1 bug).
    # lats run 90 -> -90, so origin="upper".
    ax.imshow(field, origin="upper", extent=[-180, 180, -90, 90],
              transform=ccrs.PlateCarree(), cmap=co2_cmap(), vmin=vmin,
              vmax=vmax, alpha=0.74, interpolation="bilinear", zorder=2)

    # limb ring
    ax.spines["geo"].set_edgecolor(th["limb"])
    ax.spines["geo"].set_linewidth(1.2)

    _date_label(fig, date_str, th["fg"])
    _colorbar(fig, vmin, vmax, th["fg"], th["cb_outline"])

    fig.savefig(out_path, facecolor=th["bg"])
    plt.close(fig)


def _fmt_date(vt):
    import pandas as pd
    t = pd.Timestamp(vt)
    return t.strftime("%d %b %Y  %H:%M")


def _date_label(fig, date_str, fg="white"):
    fig.text(0.035, 0.07, date_str, color=fg, fontsize=34,
             fontweight="bold", family="DejaVu Sans", ha="left", va="center")


def _colorbar(fig, vmin, vmax, fg="white", outline=(0.5, 0.5, 0.5)):
    import matplotlib as mpl
    cax = fig.add_axes([0.70, 0.085, 0.265, 0.028])
    norm = mpl.colors.Normalize(vmin=vmin, vmax=vmax)
    cb = mpl.colorbar.ColorbarBase(cax, cmap=co2_cmap(), norm=norm,
                                   orientation="horizontal")
    ticks = np.linspace(vmin, vmax, 6).round().astype(int)
    cb.set_ticks(ticks)
    cb.ax.set_xticklabels([str(t) for t in ticks], color=fg, fontsize=15)
    cb.outline.set_edgecolor(outline)
    cb.ax.tick_params(color=fg, length=4)
    fig.text(0.832, 0.145, "Carbon Dioxide", color=fg, fontsize=20,
             fontweight="bold", ha="center", va="center")
    fig.text(0.832, 0.045, "ppmv", color=fg, fontsize=14,
             ha="center", va="center")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nc", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stride", type=int, default=2)
    args = ap.parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    render(args.nc, args.out, stride=args.stride)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
