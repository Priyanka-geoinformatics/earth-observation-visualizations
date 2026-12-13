"""Download NASA merged global IR (GPM_MERGIR) for the Melissa window, subset to
the visible hemisphere, downsample, and save one compact cloud array.
Run with: python -I scripts/download_mergir.py   (reads downloaded data)
"""
import os, sys, subprocess, tempfile, datetime as dt
import numpy as np
import h5py

BASE = "https://disc2.gesdisc.eosdis.nasa.gov/data/MERGED_IR/GPM_MERGIR.1/2025"
CK = "/tmp/urs_cookies"
OUT = "data/mergir/clouds.npz"
START = dt.datetime(2025, 10, 26, 0)
END = dt.datetime(2025, 10, 29, 12)         # inclusive hourly file
# visible-hemisphere subset + downsample
LON0, LON1 = -160.0, 12.0
LAT0, LAT1 = -40.0, 62.0
STRIDE = 4                                    # ~16 km


def fetch(url, dest):
    r = subprocess.run(["curl", "-s", "-n", "-L", "-c", CK, "-b", CK,
                        "--max-time", "180", "-o", dest, url])
    return r.returncode == 0 and os.path.exists(dest) and os.path.getsize(dest) > 1_000_000


def main():
    os.makedirs("data/mergir", exist_ok=True)
    ilon = ilat = sub_lon = sub_lat = None
    tbs, times = [], []
    t = START
    nfiles = 0
    while t <= END:
        doy = t.timetuple().tm_yday
        fn = f"merg_{t:%Y%m%d%H}_4km-pixel.nc4"
        url = f"{BASE}/{doy:03d}/{fn}"
        with tempfile.NamedTemporaryFile(suffix=".nc4", delete=False) as tf:
            tmp = tf.name
        if not fetch(url, tmp):
            print("FAIL", fn); os.unlink(tmp); t += dt.timedelta(hours=1); continue
        try:
            with h5py.File(tmp, "r") as h:
                if ilon is None:
                    lon = h["lon"][:]; lat = h["lat"][:]
                    ilon = np.where((lon >= LON0) & (lon <= LON1))[0]
                    ilat = np.where((lat >= LAT0) & (lat <= LAT1))[0]
                    sub_lon = lon[ilon][::STRIDE]
                    sub_lat = lat[ilat][::STRIDE]
                for s in range(h["Tb"].shape[0]):
                    arr = h["Tb"][s][ilat[0]:ilat[-1]+1, ilon[0]:ilon[-1]+1]
                    arr = arr[::STRIDE, ::STRIDE].astype(np.int16)
                    tbs.append(arr)
                    times.append((t + dt.timedelta(minutes=30*s)).strftime("%Y-%m-%dT%H:%M"))
            nfiles += 1
        finally:
            os.unlink(tmp)
        if nfiles % 12 == 0:
            print(f"processed {nfiles} files  ({t:%Y-%m-%d %H}:00)  slices={len(tbs)}")
        t += dt.timedelta(hours=1)

    tb = np.stack(tbs)
    np.savez_compressed(OUT, tb=tb, lon=sub_lon, lat=sub_lat, times=np.array(times))
    mb = os.path.getsize(OUT) / 1e6
    print(f"DONE {len(tbs)} cloud slices  shape {tb.shape}  -> {OUT} ({mb:.0f} MB)")


if __name__ == "__main__":
    main()
