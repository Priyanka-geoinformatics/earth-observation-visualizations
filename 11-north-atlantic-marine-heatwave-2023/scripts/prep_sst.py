"""Build the daily SST-anomaly stack for the 2023 North Atlantic marine heatwave.

anomaly(day) = OISST daily SST(2023, day)  -  OISST 1991-2020 climatology(day-of-year)

Subset to the North Atlantic box + the Jun 1 - Oct 31 2023 season, roll longitude
to -180..180, and save a compact float32 stack.  -> data/sst/sst_anom.npz

Run:  python -I scripts/prep_sst.py
"""
import os
import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SST = os.path.join(HERE, "data", "sst")
REGION = dict(W=-82, E=12, S=8, N=68)
SEASON = ("2023-06-01", "2023-10-31")
STRIDE = 1   # 0.25 deg is fine; keep full res for a crisp field


def _roll_sel(ds):
    ds = ds.assign_coords(lon=(((ds.lon + 180) % 360) - 180)).sortby("lon")
    lat_desc = ds.lat[0] > ds.lat[-1]
    ds = ds.sel(lon=slice(REGION["W"], REGION["E"]),
                lat=slice(REGION["N"], REGION["S"]) if lat_desc
                else slice(REGION["S"], REGION["N"]))
    if ds.lat[0] > ds.lat[-1]:
        ds = ds.sortby("lat")
    return ds


def main():
    daily = xr.open_dataset(os.path.join(SST, "sst.day.mean.2023.nc"))
    clim = xr.open_dataset(os.path.join(SST, "sst.day.mean.ltm.1991-2020.nc"))

    daily = _roll_sel(daily).sel(time=slice(*SEASON))
    clim = _roll_sel(clim)

    lon = daily.lon.values[::STRIDE]
    lat = daily.lat.values[::STRIDE]
    times = pd.to_datetime(daily.time.values)
    doy = times.dayofyear.values

    sst = daily["sst"].values[:, ::STRIDE, ::STRIDE]          # (T,H,W)
    cl = clim["sst"].values[:, ::STRIDE, ::STRIDE]            # (366,H,W) day-of-year
    # climatology indexed by day-of-year (1..366); guard leap/length
    cl_doy = cl[np.clip(doy - 1, 0, cl.shape[0] - 1)]        # (T,H,W)

    anom = (sst - cl_doy).astype("f4")
    # land -> nan already (fill); keep as nan
    print("anom stack", anom.shape, "days", times[0].date(), "->", times[-1].date())
    print("anom range (ocean):", np.nanpercentile(anom, [1, 50, 99]))

    np.savez(os.path.join(SST, "sst_anom.npz"),
             lon=lon.astype("f4"), lat=lat.astype("f4"),
             times=np.array([t.strftime("%Y-%m-%d") for t in times]),
             anom=anom, sst=sst.astype("f4"))
    print("saved sst_anom.npz")


if __name__ == "__main__":
    main()
