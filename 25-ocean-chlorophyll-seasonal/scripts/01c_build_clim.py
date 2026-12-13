#!/usr/bin/env python
"""Build chl_clim.nc (12-month climatology) from whatever raw_YYYY.nc files exist."""
import glob, pathlib
import numpy as np
import xarray as xr

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
files = sorted(glob.glob(str(DATA / "raw_*.nc")))
print("using", len(files), "year files:", [pathlib.Path(f).name for f in files])

ds = xr.open_mfdataset(files, combine="by_coords")
chl = ds["chlorophyll"]
clim = chl.groupby("time.month").mean("time", skipna=True).rename("chlor_a").load()

latname = "latitude" if "latitude" in clim.dims else "lat"
lonname = "longitude" if "longitude" in clim.dims else "lon"
clim = clim.rename({latname: "lat", lonname: "lon"})
if clim["lat"].values[0] < clim["lat"].values[-1]:
    clim = clim.isel(lat=slice(None, None, -1))

out = DATA / "chl_clim.nc"
clim.to_netcdf(out)
valid = np.isfinite(clim.values).mean() * 100
print(f"wrote {out}  shape={clim.shape}")
print(f"lat[{clim.lat.values[0]:.1f}..{clim.lat.values[-1]:.1f}] "
      f"lon[{clim.lon.values[0]:.1f}..{clim.lon.values[-1]:.1f}]")
print(f"valid-pixel fraction {valid:.1f}%  "
      f"chl range [{np.nanmin(clim.values):.3f}, {np.nanmax(clim.values):.1f}]")
