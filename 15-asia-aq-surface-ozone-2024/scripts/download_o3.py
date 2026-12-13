"""Download GEOS-CF surface ozone (daily 06:30 UTC) for the ASIA-AQ 2024 window,
globally at 0.25 deg, from the NCCS GrADS Data Server (OPeNDAP).

Collection: aqc_tavg_1hr_g1440x721_v1 (surface air quality, hourly, 0.25 deg).
o3 = ozone volume mixing ratio dry air (mol/mol) -> *1e9 = ppbv.

Run: conda run -n melissa_viz python -I -u scripts/download_o3.py
"""
import os, time, sys
import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)
OUT = os.path.join(DATA, "o3_global_2024.npz")

URL = "https://opendap.nccs.nasa.gov/dods/gmao/geos-cf/assim/aqc_tavg_1hr_g1440x721_v1"

# Feb 1 2024 06:30 UTC -> index 53334 in this hourly series (base 2018-01-01 00:30).
BASE_IDX = 53334
NDAYS = 60          # Feb 1 .. Mar 31 2024 (2024 leap: Feb=29)
HOUR_STRIDE = 24    # one field per day at the same UTC hour

def main():
    print("opening dataset...", flush=True)
    ds = xr.open_dataset(URL, decode_times=True)
    tv = ds.time.values
    lat = ds.lat.values.astype("float32")
    lon = ds.lon.values.astype("float32")

    idxs = BASE_IDX + HOUR_STRIDE * np.arange(NDAYS)
    # sanity: first/last timestamps
    print("first field:", str(tv[idxs[0]]), "last field:", str(tv[idxs[-1]]), flush=True)

    T = len(idxs)
    o3 = np.empty((T, lat.size, lon.size), dtype="float32")
    times = []
    t0 = time.time()
    for k, i in enumerate(idxs):
        for attempt in range(4):
            try:
                sl = ds.o3.isel(time=int(i), lev=0).values.astype("float32")
                break
            except Exception as e:
                print(f"  retry {attempt} idx {i}: {e}", flush=True)
                time.sleep(3 + 3 * attempt)
        else:
            raise RuntimeError(f"failed at idx {i}")
        o3[k] = sl * 1e9  # ppbv
        times.append(str(tv[i]))
        if k % 5 == 0 or k == T - 1:
            print(f"  {k+1}/{T}  {str(tv[i])[:16]}  "
                  f"min {np.nanmin(o3[k]):.1f} max {np.nanmax(o3[k]):.1f} ppbv  "
                  f"({time.time()-t0:.0f}s)", flush=True)

    # mask fill
    o3[o3 > 1e9] = np.nan
    np.savez_compressed(OUT, o3=o3, lat=lat, lon=lon,
                        times=np.array(times))
    print("SAVED", OUT, o3.shape, flush=True)

if __name__ == "__main__":
    main()
