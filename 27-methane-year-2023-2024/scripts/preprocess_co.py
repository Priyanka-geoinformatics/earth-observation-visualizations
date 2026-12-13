"""
Scan the CAMS CO monthly files, convert to ppbv, report percentiles, and save
the colormap range. CO mass mixing ratio [kg/kg] -> ppbv:
    ppbv = kg/kg * (28.9644 / 28.0101) * 1e9 = kg/kg * 1.03407e9
"""
import os, glob, sys
import numpy as np
import xarray as xr

DATA = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data_co"))
KGKG_TO_PPBV = (28.9644 / 28.0101) * 1e9


def main():
    fs = sorted(glob.glob(os.path.join(DATA, "cams_co_*.nc")))
    if not fs:
        sys.exit("no cams_co_*.nc in data_co/")
    surf_s, all_s = [], []
    nt = 0; levels = None; grid = None
    for f in fs:
        with xr.open_dataset(f) as ds:
            co = ds["co"] * KGKG_TO_PPBV
            if levels is None:
                levels = list(np.atleast_1d(ds.pressure_level.values))
                grid = (ds.sizes["latitude"], ds.sizes["longitude"])
            nt += int(ds.sizes.get("forecast_reference_time", 1))
            s = co.sel(pressure_level=[1000, 950, 925, 900]).values.ravel()
            s = s[np.isfinite(s)]; surf_s.append(s[::7])
            a = co.values.ravel(); a = a[np.isfinite(a)]; all_s.append(a[::37])
        print("  ", os.path.basename(f), "ok", flush=True)
    surf = np.concatenate(surf_s); allv = np.concatenate(all_s)
    print(f"\ntimesteps: {nt}   levels: {levels}   grid: {grid[0]}x{grid[1]}")
    def pct(v, ps): return {p: float(np.percentile(v, p)) for p in ps}
    ps = [5, 10, 50, 90, 95, 98, 99, 99.9]
    print("SURFACE (1000-900 hPa) ppbv:", {k: round(v) for k, v in pct(surf, ps).items()})
    print("WHOLE-COLUMN ppbv:         ", {k: round(v) for k, v in pct(allv, ps).items()})
    # CO: background near p10 (transparent), plumes to ~p99 (red). Round to 10s.
    lo = round(pct(surf, [10])[10] / 10) * 10
    hi = round(pct(surf, [99])[99] / 10) * 10
    print(f"\n==> suggested CO colormap range: {lo} .. {hi} ppbv  (center~background {lo})")
    np.save(os.path.join(DATA, "co_range.npy"), np.array([lo, hi]))


if __name__ == "__main__":
    main()
