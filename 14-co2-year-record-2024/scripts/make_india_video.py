#!/usr/bin/env python
"""India-framed recreation of the NASA SVS "A Year in the Life of Earth's CO2".

Same data and colour language as the global `make_video.py`, but the study area
is reduced to India: a regional PlateCarree map (lon 66-100, lat 5-38) with the
Survey of India state boundary overlaid, instead of the global Mollweide globe.

Reuses the already-downloaded full-year CAMS XCO2 cube
(`data/fullyear_unz/data_sfc.nc`, 365 daily column-mean fields, 2024-03-01 ->
2025-02-28). No new download.

  1. crop the cube to the India box, read once (small, ~0.17 GB)
  2. render (T-1)*interp+1 frames in parallel, each temporally interpolated
     from its two bracketing days
  3. encode with ffmpeg h264_videotoolbox (melissa_viz has no libx264)

Usage:
  python make_india_video.py --interp 7 --fps 30 \
      --out output/co2_2024_india_1080p30.mp4
Quick daily cut: --interp 1 (365 frames -> ~12s).
Single test frame: --test-frame 75   (writes frames_india/_test.png, no video)
"""
import argparse
import os
import subprocess
from multiprocessing import Pool

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import cartopy.io.shapereader as shpreader
from pyproj import Transformer
from shapely.ops import transform as shp_transform
from PIL import Image

import sys
HERE = os.path.dirname(__file__)
sys.path.insert(0, HERE)
from co2_colormap import co2_cmap

# --- India framing -----------------------------------------------------------
LON0, LON1, LAT0, LAT1 = 66.0, 100.0, 5.0, 38.0
VMIN, VMAX = 418.0, 434.0          # ppmv, tuned to India's column-mean spread

NC = os.path.join(HERE, "..", "data", "fullyear_unz", "data_sfc.nc")
BASEMAP = os.path.join(HERE, "..", "assets", "basemap", "GRAY_50M_SR_OB.tif")
SOI_STATE = os.path.join(HERE, "..", "..", "India", "91", "STATE_BOUNDARY.shp")
FRAMES_DIR = os.path.join(HERE, "..", "frames_india", "seq")

THEMES = {
    "dark":  {"bg": "black", "fg": "white", "frame": (0.40, 0.44, 0.44),
              "bdy": (0.95, 0.95, 0.95), "cb_outline": (0.55, 0.55, 0.55)},
    "light": {"bg": "white", "fg": "black", "frame": (0.30, 0.30, 0.30),
              "bdy": (0.15, 0.15, 0.15), "cb_outline": (0.35, 0.35, 0.35)},
}

# globals for workers
_DAYS = _TIMES = _INTERP = _EXTENT = _BASEMAP = _BDY = _THEME = None


def load_basemap_crop():
    """Grey shaded-relief cropped to the India box, brightened + green-tinted to
    match the global render so continents read through the translucent CO2."""
    Image.MAX_IMAGE_PIXELS = None
    img = Image.open(BASEMAP).convert("RGB")
    W, H = img.width, img.height           # global -180..180 / 90..-90
    px0 = int((LON0 + 180) / 360 * W)
    px1 = int((LON1 + 180) / 360 * W)
    py0 = int((90 - LAT1) / 180 * H)
    py1 = int((90 - LAT0) / 180 * H)
    crop = img.crop((px0, py0, px1, py1))
    arr = np.asarray(crop).astype(np.float32) / 255.0
    tint = np.array([0.82, 0.88, 0.82])
    arr = 0.42 + 0.58 * arr
    return np.clip(arr * tint, 0, 1)


def load_boundary_platecarree():
    """Read the Survey of India state boundary (Lambert Conformal Conic) and
    reproject every geometry to lon/lat once, so frames just re-add cheap
    PlateCarree geometries (no per-frame reprojection)."""
    # Source CRS straight from STATE_BOUNDARY.prj (LCC on WGS84).
    src = ("+proj=lcc +lat_1=12.472944 +lat_2=35.172806 +lat_0=24 +lon_0=80 "
           "+x_0=4000000 +y_0=4000000 +datum=WGS84 +units=m +no_defs")
    tf = Transformer.from_crs(src, "EPSG:4326", always_xy=True)
    geoms = []
    for rec in shpreader.Reader(SOI_STATE).geometries():
        geoms.append(shp_transform(lambda x, y, z=None: tf.transform(x, y), rec))
    return geoms


def load_india_cube(stride=1):
    """Crop the global cube to the India box and read it in one pass."""
    ds = xr.open_dataset(NC)
    da = ds["tcco2"].squeeze()
    tdim = [d for d in da.dims if "reference_time" in d or d == "time"][0]
    da = da.transpose(tdim, "latitude", "longitude")
    lon = da["longitude"].values           # 0..360
    lat = da["latitude"].values            # 90..-90
    lonm = (lon >= LON0) & (lon <= LON1)
    latm = (lat >= LAT0) & (lat <= LAT1)
    arr = np.asarray(da.values[:, latm][:, :, lonm], dtype=np.float32)
    arr = arr[:, ::stride, ::stride]
    times = list(pd.to_datetime(ds[tdim].values))
    ds.close()
    # lats run high->low already (90..-90 subset), so origin="upper" on imshow.
    return np.ascontiguousarray(arr), times


def render_field(field, date_str, out_path, basemap, bdy, theme="dark"):
    th = THEMES[theme]
    proj = ccrs.PlateCarree()
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
    fig.patch.set_facecolor(th["bg"])

    # Map axes sized to keep India's true aspect, centred, black margins (the
    # NASA "subject on space" layout). width:height of the data box in display:
    aspect = (LON1 - LON0) * np.cos(np.deg2rad((LAT0 + LAT1) / 2)) / (LAT1 - LAT0)
    ah = 0.86
    aw = ah * (10.8 / 19.2) * aspect
    ax = fig.add_axes([0.5 - aw / 2, 0.09, aw, ah], projection=proj)
    ax.set_extent([LON0, LON1, LAT0, LAT1], crs=proj)
    ax.patch.set_facecolor(th["bg"])
    ax.axis("off")

    ax.imshow(basemap, origin="upper", extent=[LON0, LON1, LAT0, LAT1],
              transform=proj, interpolation="bilinear", zorder=1)
    ax.imshow(field, origin="upper", extent=[LON0, LON1, LAT0, LAT1],
              transform=proj, cmap=co2_cmap(), vmin=VMIN, vmax=VMAX,
              alpha=0.82, interpolation="bilinear", zorder=2)

    # neighbours' coastline faint for context, then Survey of India states.
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), linewidth=0.4,
                   edgecolor=(0.55, 0.60, 0.60), zorder=3)
    ax.add_geometries(bdy, crs=proj, facecolor="none",
                      edgecolor=th["bdy"], linewidth=0.5, zorder=4)
    for sp in ax.spines.values():
        sp.set_visible(False)

    _overlay(fig, date_str, th)
    fig.savefig(out_path, facecolor=th["bg"])
    plt.close(fig)


def _overlay(fig, date_str, th):
    fg = th["fg"]
    fig.text(0.035, 0.93, "Carbon Dioxide over India", color=fg, fontsize=36,
             fontweight="bold", ha="left", va="center")
    fig.text(0.035, 0.885, "Column-mean concentration — "
             "Copernicus Atmosphere Monitoring Service",
             color=fg, fontsize=15, ha="left", va="center", alpha=0.85)
    fig.text(0.035, 0.07, date_str, color=fg, fontsize=32, fontweight="bold",
             ha="left", va="center")
    # colorbar bottom-right
    cax = fig.add_axes([0.70, 0.085, 0.265, 0.028])
    norm = mpl.colors.Normalize(vmin=VMIN, vmax=VMAX)
    cb = mpl.colorbar.ColorbarBase(cax, cmap=co2_cmap(), norm=norm,
                                   orientation="horizontal")
    ticks = np.linspace(VMIN, VMAX, 5).round().astype(int)
    cb.set_ticks(ticks)
    cb.ax.set_xticklabels([str(t) for t in ticks], color=fg, fontsize=15)
    cb.outline.set_edgecolor(th["cb_outline"])
    cb.ax.tick_params(color=fg, length=4)
    fig.text(0.832, 0.145, "Carbon Dioxide", color=fg, fontsize=19,
             fontweight="bold", ha="center", va="center")
    fig.text(0.832, 0.045, "parts per million", color=fg, fontsize=13,
             ha="center", va="center")


# --- parallel driver ---------------------------------------------------------
def _init(days, times, interp, basemap, bdy, theme, frames_dir):
    global _DAYS, _TIMES, _INTERP, _BASEMAP, _BDY, _THEME, FRAMES_DIR
    _DAYS, _TIMES, _INTERP = days, times, interp
    _BASEMAP, _BDY, _THEME = basemap, bdy, theme
    FRAMES_DIR = frames_dir


def _render_one(i):
    out = os.path.join(FRAMES_DIR, f"f{i:05d}.png")
    if os.path.exists(out):
        return out
    T = len(_DAYS)
    pos = i / _INTERP
    a = min(int(np.floor(pos)), T - 1)
    b = min(a + 1, T - 1)
    w = pos - a
    field = _DAYS[a] if b == a else (1.0 - w) * _DAYS[a] + w * _DAYS[b]
    t = _TIMES[a] + (_TIMES[b] - _TIMES[a]) * w
    date_str = pd.Timestamp(t).strftime("%d %b %Y")
    render_field(field, date_str, out, _BASEMAP, _BDY, _THEME)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "..", "output",
                    "co2_2024_india_1080p30.mp4"))
    ap.add_argument("--interp", type=int, default=7)
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--procs", type=int, default=max(1, os.cpu_count() - 2))
    ap.add_argument("--theme", default="dark", choices=["dark", "light"])
    ap.add_argument("--test-frame", type=int, default=-1,
                    help="render only this day index to frames_india/_test.png")
    args = ap.parse_args()

    frames_dir = FRAMES_DIR if args.theme == "dark" else \
        FRAMES_DIR.replace("/seq", "/seq_light")
    os.makedirs(frames_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    print("loading India cube (stride=%d) ..." % args.stride, flush=True)
    days, times = load_india_cube(args.stride)
    basemap = load_basemap_crop()
    bdy = load_boundary_platecarree()
    print("cube %s  range %.1f-%.1f ppmv (clip %.0f-%.0f)"
          % (days.shape, np.nanmin(days), np.nanmax(days), VMIN, VMAX), flush=True)

    if args.test_frame >= 0:
        k = args.test_frame
        out = os.path.join(HERE, "..", "frames_india", "_test.png")
        render_field(days[k], pd.Timestamp(times[k]).strftime("%d %b %Y"),
                     out, basemap, bdy, args.theme)
        print("wrote", os.path.abspath(out))
        return

    T = len(days)
    n_out = T if args.interp <= 1 else (T - 1) * args.interp + 1
    print("days %d  frames %d  -> %.1fs @ %dfps"
          % (T, n_out, n_out / args.fps, args.fps), flush=True)

    with Pool(args.procs, initializer=_init,
              initargs=(days, times, args.interp, basemap, bdy, args.theme,
                        frames_dir)) as p:
        for k, _ in enumerate(p.imap_unordered(_render_one, range(n_out),
                                                chunksize=4)):
            if k % 100 == 0:
                print("  rendered %d/%d" % (k, n_out), flush=True)

    ffmpeg = os.path.expanduser("~/miniconda3/envs/melissa_viz/bin/ffmpeg")
    print("encoding ...", flush=True)
    subprocess.run([ffmpeg, "-y", "-framerate", str(args.fps),
                    "-i", os.path.join(frames_dir, "f%05d.png"),
                    "-c:v", "h264_videotoolbox", "-b:v", "12M",
                    "-pix_fmt", "yuv420p", "-vf", "scale=1920:1080",
                    args.out], check=True)
    print("DONE ->", os.path.abspath(args.out))


if __name__ == "__main__":
    main()
