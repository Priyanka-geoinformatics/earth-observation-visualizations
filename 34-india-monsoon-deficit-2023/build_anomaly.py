#!/usr/bin/env python3
"""Build India JJAS 2023 cumulative rainfall-anomaly arrays from GPM IMERG.

Climatology baseline : IMERG monthly (GPM_3IMERGM.07), 2001-2020, Jun-Sep.
Actual               : IMERG daily  (GPM_3IMERGDF.07), 1 Jun - 30 Sep 2023.

Metric (per cell, per day of season):
    cum_actual(d)  = sum of 2023 daily rainfall, 1 Jun .. day d        [mm]
    cum_clim(d)    = sum of climatological daily rate, 1 Jun .. day d   [mm]
    anomaly(d)     = cum_actual - cum_clim                              [mm]
    pct_normal(d)  = 100 * cum_actual / cum_clim                        [%]

Each granule is downloaded to a scratch dir, the India box is read out, and the
global file is deleted immediately so disk stays small. Output: data/anomaly_india.npz
"""
import os, sys, calendar, datetime, subprocess, tempfile
import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "anomaly_india.npz")
SCRATCH = os.environ.get("IMERG_SCRATCH", tempfile.gettempdir())
COOKIE = "/tmp/gdc.cookie"

BOX = (66.0, 98.0, 6.0, 38.0)   # lon_min, lon_max, lat_min, lat_max (India)
BASE_MO = "https://gpm1.gesdisc.eosdis.nasa.gov/data/GPM_L3/GPM_3IMERGM.07"
BASE_DY = "https://gpm1.gesdisc.eosdis.nasa.gov/data/GPM_L3/GPM_3IMERGDF.07"
CLIM_YEARS = range(2001, 2021)
MONTHS = [6, 7, 8, 9]


def fetch(url, dest, magic, tries=4):
    for k in range(tries):
        subprocess.run(["curl", "-s", "-n", "-c", COOKIE, "-b", COOKIE, "-L",
                        "--max-time", "240", "-o", dest, url], check=False)
        try:
            with open(dest, "rb") as fh:
                if fh.read(len(magic)) == magic:
                    return True
        except FileNotFoundError:
            pass
    return False


def read_box(path, group=None):
    ds = xr.open_dataset(path, engine="netcdf4", group=group)
    p = ds["precipitation"].isel(time=0).sel(lon=slice(BOX[0], BOX[1]),
                                             lat=slice(BOX[2], BOX[3]))
    lon = p.lon.values.copy(); lat = p.lat.values.copy()
    arr = p.values.T.astype("float32").copy()      # -> (lat, lon)
    ds.close()
    return arr, lon, lat


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    HDF = b"\x89HDF"
    lon = lat = None

    # ---- climatology: mean daily rate (mm/day) per calendar month ----
    clim_rate = {}          # month -> (sum_rate, n)
    for mon in MONTHS:
        acc = None; n = 0
        for yr in CLIM_YEARS:
            fn = f"3B-MO.MS.MRG.3IMERG.{yr}{mon:02d}01-S000000-E235959.{mon:02d}.V07B.HDF5"
            url = f"{BASE_MO}/{yr}/{fn}"
            dst = os.path.join(SCRATCH, fn)
            if not fetch(url, dst, HDF):
                print("FAIL clim", yr, mon); sys.exit(1)
            arr, lo, la = read_box(dst, group="Grid")     # mm/hr monthly mean
            os.remove(dst)
            daily = arr * 24.0                            # mm/hr -> mm/day
            acc = daily if acc is None else acc + daily
            n += 1
            if lon is None: lon, lat = lo, la
        clim_rate[mon] = acc / n
        print(f"clim month {mon}: {n} yrs, box-mean {np.nanmean(clim_rate[mon]):.2f} mm/day")

    # ---- 2023 daily actual ----
    d0 = datetime.date(2023, 6, 1); d1 = datetime.date(2023, 9, 30)
    dates = [d0 + datetime.timedelta(days=i) for i in range((d1 - d0).days + 1)]
    H, W = clim_rate[6].shape
    actual_daily = np.zeros((len(dates), H, W), dtype="float32")
    clim_daily = np.zeros((len(dates), H, W), dtype="float32")
    MAGIC_NC = b"\x89HDF"   # nc4 files are HDF5 too
    for i, dt in enumerate(dates):
        fn = f"3B-DAY.MS.MRG.3IMERG.{dt:%Y%m%d}-S000000-E235959.V07B.nc4"
        url = f"{BASE_DY}/{dt:%Y}/{dt:%m}/{fn}"
        dst = os.path.join(SCRATCH, fn)
        if not fetch(url, dst, MAGIC_NC):
            print("FAIL daily", dt); sys.exit(1)
        arr, _, _ = read_box(dst)                         # mm/day
        os.remove(dst)
        actual_daily[i] = np.where(arr < 0, 0, arr)
        clim_daily[i] = clim_rate[dt.month]
        if i % 20 == 0:
            print(f"daily {dt}  box-mean {np.nanmean(arr):.2f} mm")

    cum_actual = np.cumsum(actual_daily, axis=0)
    cum_clim = np.cumsum(clim_daily, axis=0)
    anomaly = cum_actual - cum_clim
    with np.errstate(divide="ignore", invalid="ignore"):
        pct = np.where(cum_clim > 1, 100.0 * cum_actual / cum_clim, np.nan)

    np.savez_compressed(OUT, lon=lon, lat=lat,
                        dates=np.array([d.strftime("%Y%m%d") for d in dates]),
                        cum_actual=cum_actual.astype("float32"),
                        cum_clim=cum_clim.astype("float32"),
                        anomaly=anomaly.astype("float32"),
                        pct=pct.astype("float32"))
    fin = anomaly[-1]
    print(f"\nwrote {OUT}")
    print(f"season-end India-box mean anomaly: {np.nanmean(fin):.1f} mm")
    print(f"season-end India-box mean % of normal: {np.nanmean(pct[-1]):.1f}%")


if __name__ == "__main__":
    main()
