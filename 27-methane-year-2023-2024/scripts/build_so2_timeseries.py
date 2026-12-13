"""
Flatten the raw CAMS SO2 forecast chunks (forecast_reference_time x
forecast_period) into one clean, continuous 6-hourly time series:
  so2(time, pressure_level, latitude, longitude)  [kg/kg]
Also report ppbv percentiles and save the colormap range.

SO2 mass mixing ratio [kg/kg] -> ppbv:
    ppbv = kg/kg * (28.9644 / 64.066) * 1e9 = kg/kg * 4.5212e8
"""
import os, glob, sys
import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.abspath(os.path.join(HERE, "..", "data_so2", "raw"))
DATA = os.path.abspath(os.path.join(HERE, "..", "data_so2"))
OUT = os.path.join(DATA, "so2_timeseries.nc")
KGKG_TO_PPBV = (28.9644 / 64.066) * 1e9


def load_chunk(f):
    ds = xr.open_dataset(f)
    rt = ds["forecast_reference_time"].values          # (R,)
    fp = ds["forecast_period"].values                  # (P,) timedeltas
    da = ds["so2"]                                      # (R, P, lev, lat, lon) in some order
    # ensure dim order
    da = da.transpose("forecast_reference_time", "forecast_period",
                       "pressure_level", "latitude", "longitude")
    arr = da.values
    R, P = arr.shape[0], arr.shape[1]
    times, slabs = [], []
    for i in range(R):
        for j in range(P):
            vt = np.datetime64(rt[i]) + fp[j]
            times.append(vt); slabs.append(arr[i, j])
    lev = ds["pressure_level"].values
    lat = ds["latitude"].values; lon = ds["longitude"].values
    ds.close()
    return times, slabs, lev, lat, lon


def main():
    fs = sorted(glob.glob(os.path.join(RAW, "cams_so2_*.nc")))
    if not fs:
        sys.exit("no cams_so2_*.nc in data_so2/raw/")
    all_t, all_s = [], []
    lev = lat = lon = None
    for f in fs:
        t, s, lv, la, lo = load_chunk(f)
        if lev is None:
            lev, lat, lon = lv, la, lo
        all_t += t; all_s += s
        print("  ", os.path.basename(f), f"{len(t)} steps", flush=True)
    t = np.array(all_t, dtype="datetime64[ns]")
    order = np.argsort(t)
    t = t[order]
    data = np.stack([all_s[i] for i in order]).astype(np.float32)  # (T, lev, lat, lon)
    # drop duplicate valid-times (chunk overlaps), keep first
    _, uniq = np.unique(t, return_index=True)
    t = t[uniq]; data = data[uniq]
    print(f"\ntime steps: {len(t)}  ({t[0]} .. {t[-1]})   levels: {list(lev)}   grid: {len(lat)}x{len(lon)}")

    out = xr.Dataset(
        {"so2": (("time", "pressure_level", "latitude", "longitude"), data)},
        coords={"time": t, "pressure_level": lev, "latitude": lat, "longitude": lon},
    )
    out.to_netcdf(OUT)
    print("wrote", OUT, f"{os.path.getsize(OUT)/1e6:.1f} MB")

    # ---- percentiles / colormap range (ppbv) ----
    ppb = data * KGKG_TO_PPBV
    col = ppb.reshape(ppb.shape[0], ppb.shape[1], -1)  # (T, lev, cells)
    flat = ppb.ravel(); flat = flat[np.isfinite(flat)]
    def pct(v, ps): return {p: float(np.percentile(v, p)) for p in ps}
    ps = [50, 90, 99, 99.9, 99.99, 100]
    print("WHOLE-FIELD SO2 ppbv:", {k: round(v, 3) for k, v in pct(flat[::17], ps).items()})
    # Volcanic plume: background ~0, plume reaches the far upper tail. Transparent
    # at a near-zero floor; saturate near a high percentile so the plume glows red.
    lo = 0.5
    hi = round(float(np.percentile(flat, 99.95)), 1)
    hi = max(hi, 20.0)
    print(f"\n==> suggested SO2 colormap range: {lo} .. {hi} ppbv")
    np.save(os.path.join(DATA, "so2_range.npy"), np.array([lo, hi]))


if __name__ == "__main__":
    main()
