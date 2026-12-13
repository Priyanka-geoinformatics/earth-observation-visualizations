"""Download GEOS-CF surface PM2.5 (daily 06:30 UTC) for the ASIA-AQ 2024 window,
globally at 0.25 deg, from the NCCS GrADS Data Server (OPeNDAP).

Collection aqc_tavg_1hr_g1440x721_v1, var `pm25_rh35_gcc` = surface PM2.5 at RH 35%
(micrograms per cubic metre; no unit scaling).

Run: conda run -n melissa_viz python -I -u scripts/download_pm25.py
"""
import os, time
import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)
OUT = os.path.join(DATA, "pm25_global_2024.npz")

URL = "https://opendap.nccs.nasa.gov/dods/gmao/geos-cf/assim/aqc_tavg_1hr_g1440x721_v1"
VAR = "pm25_rh35_gcc"
BASE_IDX = 53334      # Feb 1 2024 06:30 UTC
NDAYS = 60            # Feb 1 .. Mar 31 2024
HOUR_STRIDE = 24


def main():
    print("opening dataset...", flush=True)
    ds = xr.open_dataset(URL, decode_times=True)
    tv = ds.time.values
    lat = ds.lat.values.astype("float32")
    lon = ds.lon.values.astype("float32")
    idxs = BASE_IDX + HOUR_STRIDE * np.arange(NDAYS)
    print("first:", str(tv[idxs[0]]), "last:", str(tv[idxs[-1]]), flush=True)

    T = len(idxs)
    arr = np.empty((T, lat.size, lon.size), dtype="float32")
    times = []
    t0 = time.time()
    for k, i in enumerate(idxs):
        for attempt in range(4):
            try:
                sl = ds[VAR].isel(time=int(i), lev=0).values.astype("float32")
                break
            except Exception as e:
                print(f"  retry {attempt} idx {i}: {e}", flush=True)
                time.sleep(3 + 3 * attempt)
        else:
            raise RuntimeError(f"failed at idx {i}")
        arr[k] = sl
        times.append(str(tv[i]))
        if k % 5 == 0 or k == T - 1:
            v = arr[k]; v = v[v < 1e14]
            print(f"  {k+1}/{T}  {str(tv[i])[:16]}  "
                  f"min {np.nanmin(v):.1f} max {np.nanmax(v):.1f} ug/m3  "
                  f"({time.time()-t0:.0f}s)", flush=True)

    arr[arr > 1e14] = np.nan
    np.savez_compressed(OUT, pm25=arr, lat=lat, lon=lon, times=np.array(times))
    print("SAVED", OUT, arr.shape, flush=True)


if __name__ == "__main__":
    main()
