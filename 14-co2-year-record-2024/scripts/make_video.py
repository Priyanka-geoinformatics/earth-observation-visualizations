#!/usr/bin/env python
"""Assemble the CO2 video from CAMS XCO2 (monthly zips or one full-year nc).

  1. load daily tcco2 fields (roll lon, stride)  -> days (T,H,W)
  2. render n_out = (T-1)*interp+1 frames in parallel; each worker interpolates
     its own frame from the two bracketing days (keeps only the ~2.4 GB daily
     stack in memory, shared copy-on-write across workers, not a 19 GB stack)
  3. encode with ffmpeg h264_videotoolbox (melissa_viz has no libx264)

Usage:
  python make_video.py --ncdir data/monthly --interp 8 --fps 30 \
      --out output/co2_2024_record_1080p30.mp4
Quick daily cut: --interp 1 (365 frames -> ~12s at 30fps).
"""
import argparse
import glob
import os
import subprocess
import zipfile
from multiprocessing import Pool

import numpy as np
import pandas as pd
import xarray as xr

import sys
sys.path.insert(0, os.path.dirname(__file__))
import render_frame as rf

FFMPEG = os.path.expanduser("~/miniconda3/envs/melissa_viz/bin/ffmpeg")
FRAMES_ROOT = os.path.join(os.path.dirname(__file__), "..", "frames")
FRAMES_DIR = os.path.join(FRAMES_ROOT, "seq")  # overridden per theme in main()

# Globals shared with worker processes (populated by _init).
_DAYS = _TIMES = _INTERP = _LONS = _LATS = _BASEMAP = _VMIN = _VMAX = _THEME = None


def _init(days, times, interp, lons, lats, basemap, vmin, vmax, theme, frames_dir):
    global _DAYS, _TIMES, _INTERP, _LONS, _LATS, _BASEMAP, _VMIN, _VMAX, _THEME
    global FRAMES_DIR
    _DAYS, _TIMES, _INTERP = days, times, interp
    _LONS, _LATS, _BASEMAP, _VMIN, _VMAX = lons, lats, basemap, vmin, vmax
    _THEME, FRAMES_DIR = theme, frames_dir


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
    date_str = pd.Timestamp(t).strftime("%d %b %Y  %H:%M")
    rf.render_field(field, _LONS, _LATS, date_str, out, _BASEMAP, _VMIN, _VMAX,
                    _THEME)
    return out


def open_monthly(ncdir):
    """Unzip + concatenate the monthly CAMS zips into one time-ordered dataset."""
    zips = sorted(glob.glob(os.path.join(ncdir, "cams_xco2_*.nc.zip")))
    if not zips:
        raise SystemExit(f"no monthly zips in {ncdir}")
    unz = os.path.join(ncdir, "unz")
    os.makedirs(unz, exist_ok=True)
    ncs = []
    for z in zips:
        tag = os.path.basename(z).replace("cams_xco2_", "").replace(".nc.zip", "")
        d = os.path.join(unz, tag)
        os.makedirs(d, exist_ok=True)
        with zipfile.ZipFile(z) as zf:
            zf.extractall(d)
        ncs.extend(glob.glob(os.path.join(d, "*.nc")))
    ds = xr.open_mfdataset(sorted(ncs), combine="nested",
                           concat_dim="forecast_reference_time")
    return ds.sortby("forecast_reference_time")


def load_days(nc_path, ncdir, stride):
    """Read the whole tcco2 cube in ONE pass, then roll longitude + stride in
    numpy. The CAMS file is chunked (1,73,361,720) with shuffle+deflate, so a
    per-timestep read decompresses a ~1.9 GB chunk-block each time (~690 GB of
    decompression over 365 days). Reading the full variable once decompresses
    every chunk exactly once (~9.5 GB in RAM) and is ~100x faster."""
    ds = open_monthly(ncdir) if ncdir else xr.open_dataset(nc_path)
    da = ds["tcco2"].squeeze()
    tdim = [d for d in da.dims if "reference_time" in d or d == "time"]
    tdim = tdim[0] if tdim else da.dims[0]
    da = da.transpose(tdim, "latitude", "longitude")
    times = list(pd.to_datetime(ds[tdim].values))

    print("  reading full cube (one decompression pass) ...", flush=True)
    arr = np.asarray(da.values)                       # (T, H, W), ~9.5 GB
    lons = da["longitude"].values
    lats = da["latitude"].values

    if lons.max() > 180:                              # roll 0..360 -> -180..180
        new_lon = ((lons + 180.0) % 360.0) - 180.0
        order = np.argsort(new_lon)
        arr = arr[:, :, order]
        lons = new_lon[order]

    arr = arr[:, ::stride, ::stride].astype(np.float32, copy=False)
    lons = lons[::stride]
    lats = lats[::stride]
    ds.close()
    return np.ascontiguousarray(arr), times, lons, lats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nc", help="single netCDF (full-year request)")
    ap.add_argument("--ncdir", help="directory of monthly .nc.zip files")
    ap.add_argument("--out", required=True)
    ap.add_argument("--interp", type=int, default=8, help="temporal interp factor")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--stride", type=int, default=2, help="spatial downsample")
    ap.add_argument("--procs", type=int, default=max(1, os.cpu_count() - 2))
    ap.add_argument("--vmin", type=float, default=rf.VMIN)
    ap.add_argument("--vmax", type=float, default=rf.VMAX)
    ap.add_argument("--theme", default="dark", choices=["dark", "light"])
    args = ap.parse_args()

    # Per-theme frame dir so a light render never clobbers the dark frames.
    frames_dir = os.path.join(FRAMES_ROOT,
                              "seq" if args.theme == "dark" else "seq_light")
    os.makedirs(frames_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    print("loading daily fields (stride=%d) ..." % args.stride)
    days, times, lons, lats = load_days(args.nc, args.ncdir, args.stride)
    T = len(days)
    n_out = T if args.interp <= 1 else (T - 1) * args.interp + 1
    print("days: %d  frames: %d  -> %.1fs @ %dfps  (stack %.1f GB)"
          % (T, n_out, n_out / args.fps, args.fps, days.nbytes / 1e9))

    basemap = rf.load_basemap()
    print("rendering on %d procs (theme=%s) ..." % (args.procs, args.theme))
    with Pool(args.procs, initializer=_init,
              initargs=(days, times, args.interp, lons, lats, basemap,
                        args.vmin, args.vmax, args.theme, frames_dir)) as p:
        for k, _ in enumerate(p.imap_unordered(_render_one, range(n_out), chunksize=4)):
            if k % 100 == 0:
                print("  rendered %d/%d" % (k, n_out), flush=True)

    print("encoding ...")
    cmd = [FFMPEG, "-y", "-framerate", str(args.fps),
           "-i", os.path.join(frames_dir, "f%05d.png"),
           "-c:v", "h264_videotoolbox", "-b:v", "12M", "-pix_fmt", "yuv420p",
           "-vf", "scale=1920:1080", args.out]
    subprocess.run(cmd, check=True)
    print("DONE ->", args.out)


if __name__ == "__main__":
    main()
