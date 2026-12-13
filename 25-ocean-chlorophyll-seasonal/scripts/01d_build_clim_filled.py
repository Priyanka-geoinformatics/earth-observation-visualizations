#!/usr/bin/env python
"""
Build a 12-month chlorophyll climatology from whatever raw_YYYY.nc exist, then
close SMALL no-data gaps with bounded neighbor interpolation (in log space).
Large genuine voids (polar winter) stay NaN -> render as dark.
"""
import os
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import glob, pathlib
import numpy as np
import xarray as xr
from scipy import ndimage

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FILL_ITERS = 8          # each iter grows fill ~1 px; 8 -> closes holes up to ~16px wide

def fill_gaps_log(logfield, iters=FILL_ITERS):
    """Iteratively fill NaNs with the mean of valid 3x3 neighbors (lon periodic)."""
    a = logfield.copy()
    for _ in range(iters):
        nan = np.isnan(a)
        if not nan.any():
            break
        filled = np.where(nan, 0.0, a)
        valid = (~nan).astype(np.float32)
        num = ndimage.uniform_filter(filled, size=3, mode=("nearest", "wrap"))
        den = ndimage.uniform_filter(valid,  size=3, mode=("nearest", "wrap"))
        with np.errstate(invalid="ignore", divide="ignore"):
            avg = num / den
        take = nan & (den > 0)
        a[take] = avg[take]
    return a

def main():
    files = sorted(glob.glob(str(DATA / "raw_*.nc")))
    print("using", len(files), "year files:", [pathlib.Path(f).name for f in files], flush=True)
    ds = xr.open_mfdataset(files, combine="by_coords")
    chlvar = "chlor_a" if "chlor_a" in ds.data_vars else "chlorophyll"
    chl = ds[chlvar]
    if "altitude" in chl.dims:
        chl = chl.isel(altitude=0, drop=True)
    # sensor label from file metadata (title/instrument), fallback by grid
    title = str(ds.attrs.get("title", "")) + " " + str(ds.attrs.get("instrument", ""))
    if "VIIRS" in title:
        sensor = "NOAA S-NPP VIIRS"
    elif "MODIS" in title or "Aqua" in title:
        sensor = "MODIS-Aqua"
    else:
        sensor = "NOAA S-NPP VIIRS" if chlvar == "chlor_a" else "MODIS-Aqua"
    clim = chl.groupby("time.month").mean("time", skipna=True).rename("chlor_a").load()

    latname = "latitude" if "latitude" in clim.dims else "lat"
    lonname = "longitude" if "longitude" in clim.dims else "lon"
    clim = clim.rename({latname: "lat", lonname: "lon"})
    if clim["lat"].values[0] < clim["lat"].values[-1]:
        clim = clim.isel(lat=slice(None, None, -1))

    import re
    yrs = sorted({int(re.search(r"raw_(\d{4})", pathlib.Path(f).name).group(1)) for f in files})
    yr_label = f"{yrs[0]}–{yrs[-1]}" if len(yrs) > 1 else str(yrs[0])

    arr = clim.values.astype(np.float32)             # (12, lat, lon)
    before = np.isnan(arr).mean() * 100
    CMIN, CMAX = 0.02, 20.0
    for m in range(arr.shape[0]):
        logm = np.log10(np.clip(arr[m], CMIN, CMAX))
        logm[~np.isfinite(arr[m])] = np.nan
        logm = fill_gaps_log(logm)
        arr[m] = 10.0 ** logm                        # back to linear mg/m^3
    after = np.isnan(arr).mean() * 100
    clim.values = arr
    clim.attrs["clim_years"] = yr_label
    clim.attrs["sensor"] = sensor
    clim.attrs["statistic"] = (f"climatological monthly mean of chlorophyll-a "
                               f"(mean across years {yr_label}; small gaps filled)")
    clim.attrs["source"] = f"{sensor} science-quality monthly chlor_a via NOAA CoastWatch ERDDAP"
    print(f"sensor={sensor}", flush=True)

    out = DATA / "chl_clim.nc"
    clim.to_netcdf(out)
    print(f"stamped years={yr_label}", flush=True)
    print(f"wrote {out}  shape={clim.shape}", flush=True)
    print(f"NaN fraction  before fill {before:.1f}%  ->  after {after:.1f}%", flush=True)

if __name__ == "__main__":
    main()
