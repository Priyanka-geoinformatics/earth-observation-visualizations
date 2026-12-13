"""Download GEOS-CF surface SO2 (daily 06:30 UTC) for the ASIA-AQ 2024 window,
globally at 0.25 deg, from NCCS OPeNDAP. Collection aqc_tavg_1hr_g1440x721_v1,
var `so2` = CO volume mixing ratio dry air (mol/mol) -> *1e9 = ppbv.

Run: conda run -n melissa_viz python -I -u scripts/download_co.py
"""
import os, time
import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data"); os.makedirs(DATA, exist_ok=True)
OUT = os.path.join(DATA, "so2_global_2024.npz")
URL = "https://opendap.nccs.nasa.gov/dods/gmao/geos-cf/assim/aqc_tavg_1hr_g1440x721_v1"
VAR = "so2"; BASE_IDX = 53334; NDAYS = 60; HOUR_STRIDE = 24


def open_ds():
    for attempt in range(8):
        try:
            return xr.open_dataset(URL, decode_times=True)
        except Exception as e:
            print(f"  open retry {attempt}: {e}", flush=True)
            time.sleep(5 + 5 * attempt)
    raise RuntimeError("could not open dataset")


def main():
    print("opening dataset...", flush=True)
    ds = open_ds()
    tv = ds.time.values; lat = ds.lat.values.astype("float32"); lon = ds.lon.values.astype("float32")
    idxs = BASE_IDX + HOUR_STRIDE * np.arange(NDAYS)
    print("first:", str(tv[idxs[0]]), "last:", str(tv[idxs[-1]]), flush=True)
    T = len(idxs); arr = np.empty((T, lat.size, lon.size), dtype="float32"); times = []
    t0 = time.time()
    for k, i in enumerate(idxs):
        for attempt in range(6):
            try:
                sl = ds[VAR].isel(time=int(i), lev=0).values.astype("float32"); break
            except Exception as e:
                print(f"  retry {attempt} idx {i}: {e}", flush=True)
                time.sleep(4 + 4 * attempt)
                try:
                    ds = open_ds()   # reopen on server error
                except Exception:
                    pass
        else:
            raise RuntimeError(f"failed at idx {i}")
        arr[k] = sl * 1e9  # ppbv
        times.append(str(tv[i]))
        if k % 5 == 0 or k == T - 1:
            v = arr[k]; v = v[v < 1e14]
            print(f"  {k+1}/{T}  {str(tv[i])[:16]}  min {np.nanmin(v):.0f} max {np.nanmax(v):.0f} ppbv  ({time.time()-t0:.0f}s)", flush=True)
    arr[arr > 1e14] = np.nan
    np.savez_compressed(OUT, so2=arr, lat=lat, lon=lon, times=np.array(times))
    print("SAVED", OUT, arr.shape, flush=True)


if __name__ == "__main__":
    main()
