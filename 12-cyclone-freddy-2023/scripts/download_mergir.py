"""Download NASA merged global IR (GPM_MERGIR) for the Cyclone Freddy window,
subset to the storm's longitude band, downsample, and build one compact cloud
array (the gray IR cloud deck, equivalent to the GOES-IR layer the SVS used).

Freddy spans 38 days, so this is the heavy download (~22 MB/file, ~300 files at
3-hourly). It is CHECKPOINTED and RESUMABLE: each slice is cached as a small
.npy under data/mergir/cache/, already-cached times are skipped on restart, and
the packed clouds.npz (what build_globe.py reads) is rewritten every PACK_EVERY
files and at the end. Safe to kill and rerun.

Run with:  python -I scripts/download_mergir.py   (reads downloaded data)
"""
import os, sys, glob, subprocess, tempfile, datetime as dt
import numpy as np
import h5py

BASE = "https://disc2.gesdisc.eosdis.nasa.gov/data/MERGED_IR/GPM_MERGIR.1/2023"
CK = "/tmp/urs_cookies"
CACHE = "data/mergir/cache"
GRID = "data/mergir/grid.npz"
OUT = "data/mergir/clouds.npz"
START = dt.datetime(2023, 2, 4, 0)
END = dt.datetime(2023, 3, 14, 12)
CADENCE_HR = 3
LON0, LON1 = 15.0, 128.0           # storm band + margin for the following camera
LAT0, LAT1 = -42.0, 2.0
STRIDE = 4                          # ~16 km
PACK_EVERY = 12


def fetch(url, dest):
    r = subprocess.run(["curl", "-s", "-n", "-L", "-c", CK, "-b", CK,
                        "--max-time", "180", "-o", dest, url])
    return r.returncode == 0 and os.path.exists(dest) and os.path.getsize(dest) > 1_000_000


def pack():
    """Assemble all cached slices (sorted by time) + grid into clouds.npz."""
    if not os.path.exists(GRID):
        return
    g = np.load(GRID)
    paths = sorted(glob.glob(f"{CACHE}/*.npy"))
    if not paths:
        return
    times = [os.path.splitext(os.path.basename(p))[0] for p in paths]
    tb = np.stack([np.load(p) for p in paths])
    times = [t.replace("_", ":") for t in times]      # 2023-02-04T00_00 -> ...00:00
    np.savez_compressed(OUT, tb=tb, lon=g["lon"], lat=g["lat"], times=np.array(times))
    return tb.shape


def main():
    os.makedirs(CACHE, exist_ok=True)
    t = START
    nfetch = nfail = nskip = 0
    while t <= END:
        key = t.strftime("%Y-%m-%dT%H_%M")
        cpath = f"{CACHE}/{key}.npy"
        if os.path.exists(cpath):
            nskip += 1; t += dt.timedelta(hours=CADENCE_HR); continue
        doy = t.timetuple().tm_yday
        fn = f"merg_{t:%Y%m%d%H}_4km-pixel.nc4"
        url = f"{BASE}/{doy:03d}/{fn}"
        with tempfile.NamedTemporaryFile(suffix=".nc4", delete=False) as tf:
            tmp = tf.name
        if not fetch(url, tmp):
            print("FAIL", fn); os.unlink(tmp); nfail += 1
            t += dt.timedelta(hours=CADENCE_HR); continue
        try:
            with h5py.File(tmp, "r") as h:
                if not os.path.exists(GRID):
                    lon = h["lon"][:]; lat = h["lat"][:]
                    ilon = np.where((lon >= LON0) & (lon <= LON1))[0]
                    ilat = np.where((lat >= LAT0) & (lat <= LAT1))[0]
                    np.savez(GRID, lon=lon[ilon][::STRIDE], lat=lat[ilat][::STRIDE],
                             ilon0=ilon[0], ilon1=ilon[-1], ilat0=ilat[0], ilat1=ilat[-1])
                g = np.load(GRID)
                arr = h["Tb"][0][int(g["ilat0"]):int(g["ilat1"])+1,
                                 int(g["ilon0"]):int(g["ilon1"])+1]
                arr = arr[::STRIDE, ::STRIDE].astype(np.int16)
            np.save(cpath, arr)
            nfetch += 1
        finally:
            os.unlink(tmp)
        if nfetch % PACK_EVERY == 0:
            shp = pack()
            print(f"fetched {nfetch} (skip {nskip}, fail {nfail})  at {t:%Y-%m-%d %H}:00  packed {shp}")
        t += dt.timedelta(hours=CADENCE_HR)

    shp = pack()
    mb = os.path.getsize(OUT) / 1e6 if os.path.exists(OUT) else 0
    print(f"DONE fetched {nfetch}, cached-total {len(glob.glob(CACHE+'/*.npy'))}, "
          f"fail {nfail}  -> {OUT} shape {shp} ({mb:.0f} MB)")


if __name__ == "__main__":
    main()
