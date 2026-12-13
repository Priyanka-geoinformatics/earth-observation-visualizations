"""
Load the monthly EAC4 methane files, convert to ppbv, report the statistics
needed to choose the colormap range, and (optionally) write a single combined
NetCDF for the renderer.

ch4_c is a dry-air mass mixing ratio [kg kg-1]. Mole fraction (ppbv):
    ppbv = ch4_c * (M_air / M_ch4) * 1e9 = ch4_c * (28.9644 / 16.0425) * 1e9
         = ch4_c * 1.80550e9
"""
import os, glob, sys
import numpy as np
import xarray as xr

DATA = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
KGKG_TO_PPBV = (28.9644 / 16.0425) * 1e9  # 1.80550e9


def files():
    fs = sorted(glob.glob(os.path.join(DATA, "eac4_ch4_*.nc")))
    if not fs:
        sys.exit("no eac4_ch4_*.nc files found in data/")
    return fs


def main():
    fs = files()
    print(f"scanning {len(fs)} files (no dask; per-file eager load):")
    surf_samples, all_samples = [], []
    nt_total = 0
    levels = None; grid = None; t0 = t1 = None
    for f in fs:
        with xr.open_dataset(f) as ds:
            ch4 = (ds["ch4_c"] * KGKG_TO_PPBV)
            if levels is None:
                levels = list(ds.pressure_level.values)
                grid = (ds.sizes["latitude"], ds.sizes["longitude"])
            tvals = ds.valid_time.values
            if t0 is None: t0 = tvals[0]
            t1 = tvals[-1]
            nt_total += ds.sizes["valid_time"]
            # surface layer (1000-900 hPa), full; subsample spatially to keep memory low
            surf = ch4.sel(pressure_level=[1000, 950, 925, 900]).values.ravel()
            surf = surf[np.isfinite(surf)]
            surf_samples.append(surf[::7])
            col = ch4.values.ravel(); col = col[np.isfinite(col)]
            all_samples.append(col[::37])
        print("  ", os.path.basename(f), "ok")

    surf = np.concatenate(surf_samples); allv = np.concatenate(all_samples)
    print(f"\ntimesteps: {nt_total}  ({str(t0)[:10]} .. {str(t1)[:10]})")
    print("pressure levels:", levels)
    print("grid:", grid[0], "x", grid[1])

    def pct(v, ps): return {p: float(np.percentile(v, p)) for p in ps}
    ps = [1, 2, 5, 50, 95, 98, 99]
    print("\nSURFACE-LAYER (1000-900 hPa) percentiles ppbv:", {k: round(v) for k, v in pct(surf, ps).items()})
    print("WHOLE-COLUMN percentiles ppbv:              ", {k: round(v) for k, v in pct(allv, ps).items()})
    lo, hi = pct(surf, [2, 98]).values()
    lo = round(lo / 5) * 5; hi = round(hi / 5) * 5
    print(f"\n==> suggested colormap range for methane: {lo} .. {hi} ppbv")
    np.save(os.path.join(DATA, "ch4_range.npy"), np.array([lo, hi]))


if __name__ == "__main__":
    main()
