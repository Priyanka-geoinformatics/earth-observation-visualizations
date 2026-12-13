#!/usr/bin/env python
"""
Build a 12-month Sea Surface Salinity climatology from the monthly
raw_YYYY-MM.nc files, then close SMALL coastal/ice no-data gaps with bounded
neighbour interpolation. Large genuine voids (sea ice, land) stay NaN.

Input : data/raw_*.nc   (SMAP JPL CAP monthly, var smap_sss, PSU)
Output: data/sss_clim.nc (var smap_sss, dims month/lat/lon, descending lat)
"""
import os
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import glob, pathlib, re
import numpy as np
import xarray as xr
from scipy import ndimage

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FILL_ITERS = 5          # ~5 px of coastal gap-closing; plumes are valid data, untouched

def fill_gaps(field, iters=FILL_ITERS):
    """Iteratively fill NaNs with the mean of valid 3x3 neighbours (lon periodic)."""
    a = field.copy()
    for _ in range(iters):
        nan = np.isnan(a)
        if not nan.any():
            break
        filled = np.where(nan, 0.0, a)
        valid  = (~nan).astype(np.float32)
        num = ndimage.uniform_filter(filled, size=3, mode=("nearest", "wrap"))
        den = ndimage.uniform_filter(valid,  size=3, mode=("nearest", "wrap"))
        with np.errstate(invalid="ignore", divide="ignore"):
            avg = num / den
        take = nan & (den > 0)
        a[take] = avg[take]
    return a

def main():
    files = sorted(glob.glob(str(DATA / "raw_*.nc")))
    print("using", len(files), "monthly files", flush=True)
    ds = xr.open_mfdataset(files, combine="by_coords")
    sss = ds["smap_sss"]
    latname = "latitude" if "latitude" in sss.dims else "lat"
    lonname = "longitude" if "longitude" in sss.dims else "lon"
    sss = sss.rename({latname: "lat", lonname: "lon"})

    clim = sss.groupby("time.month").mean("time", skipna=True).rename("smap_sss").load()
    if clim["lat"].values[0] < clim["lat"].values[-1]:
        clim = clim.isel(lat=slice(None, None, -1))        # descending lat for origin="upper"

    yrs = sorted({int(re.search(r"raw_(\d{4})", pathlib.Path(f).name).group(1)) for f in files})
    yr_label = f"{yrs[0]}–{yrs[-1]}" if len(yrs) > 1 else str(yrs[0])

    arr = clim.values.astype(np.float32)                   # (12, lat, lon)
    before = np.isnan(arr).mean() * 100
    for m in range(arr.shape[0]):
        arr[m] = fill_gaps(arr[m])
    after = np.isnan(arr).mean() * 100
    clim.values = arr

    clim.attrs["clim_years"] = yr_label
    clim.attrs["sensor"]     = "NASA Soil Moisture Active Passive (SMAP)"
    clim.attrs["product"]    = "SMAP JPL CAP Level-3 monthly SSS V5 (0.25°)"
    clim.attrs["statistic"]  = (f"climatological monthly mean sea surface salinity "
                                f"(mean across years {yr_label}; small gaps filled)")
    clim.attrs["source"]     = "NASA PO.DAAC  (Earthdata)"
    clim.attrs["units"]      = "PSU"

    out = DATA / "sss_clim.nc"
    clim.to_netcdf(out)
    print(f"wrote {out}  shape={clim.shape}  years={yr_label}", flush=True)
    print(f"NaN fraction  before {before:.1f}%  ->  after {after:.1f}%", flush=True)
    # quick value sanity
    v = arr[np.isfinite(arr)]
    print(f"SSS range p1..p99: {np.percentile(v,1):.1f} .. {np.percentile(v,99):.1f} PSU", flush=True)

if __name__ == "__main__":
    main()
