#!/usr/bin/env python
"""
Build a 12-month chlorophyll climatology from NOAA ERDDAP (no Earthdata login).
Source: erdMH1chlamday = Chlorophyll-a, Aqua MODIS NPP L3SMI, Global 4km, monthly.
Downloads N full years at 4x stride, averages by calendar month.
"""
import subprocess, pathlib, sys
import numpy as np
import xarray as xr

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"; DATA.mkdir(exist_ok=True)

YEARS  = range(2016, 2022)          # 2016..2021 inclusive -> 6 years
STRIDE = 4                          # 4320x8640 -> 1080x2160
BASE   = "https://coastwatch.pfeg.noaa.gov/erddap/griddap/erdMH1chlamday.nc"

def url(y):
    sub = f"chlorophyll[({y}-01-01T00:00:00Z):({y}-12-31T00:00:00Z)]" \
          f"[0:{STRIDE}:4319][0:{STRIDE}:8639]"
    return f"{BASE}?{sub}"

def fetch_year(y):
    import time
    out = DATA / f"raw_{y}.nc"
    if out.exists() and out.stat().st_size > 1_000_000:
        print(f"  have {out.name}", flush=True); return out
    for attempt in range(1, 6):
        print(f"  downloading {y} (attempt {attempt}) ...", flush=True)
        r = subprocess.run(["curl", "-g", "-sS", "-L", "--max-time", "600",
                            "--retry", "4", "--retry-delay", "8", "--retry-all-errors",
                            "-o", str(out), url(y)])
        if r.returncode == 0 and out.exists() and out.stat().st_size > 1_000_000:
            print(f"  got {out.name}  {out.stat().st_size/1e6:.0f} MB", flush=True)
            return out
        out.unlink(missing_ok=True)
        wait = 15 * attempt
        print(f"  attempt {attempt} failed; waiting {wait}s", flush=True)
        time.sleep(wait)
    sys.exit(f"download failed for {y} after retries")

def main():
    files = [fetch_year(y) for y in YEARS]
    print("building climatology...", flush=True)
    ds = xr.open_mfdataset([str(f) for f in files], combine="by_coords")
    chl = ds["chlorophyll"]
    clim = chl.groupby("time.month").mean("time", skipna=True)  # (month, lat, lon)
    clim = clim.rename("chlor_a").load()
    # normalise coord names / orientation to lat descending (90..-90)
    latname = "latitude" if "latitude" in clim.dims else "lat"
    lonname = "longitude" if "longitude" in clim.dims else "lon"
    clim = clim.rename({latname: "lat", lonname: "lon"})
    if clim["lat"].values[0] < clim["lat"].values[-1]:
        clim = clim.isel(lat=slice(None, None, -1))
    out = DATA / "chl_clim.nc"
    clim.to_netcdf(out)
    print(f"wrote {out}  shape={clim.shape}  "
          f"lat[{clim.lat.values[0]:.1f}..{clim.lat.values[-1]:.1f}] "
          f"lon[{clim.lon.values[0]:.1f}..{clim.lon.values[-1]:.1f}]", flush=True)
    valid = np.isfinite(clim.values).mean()*100
    print(f"valid-pixel fraction: {valid:.1f}%  "
          f"chl range [{np.nanmin(clim.values):.3f}, {np.nanmax(clim.values):.1f}]", flush=True)

if __name__ == "__main__":
    main()
