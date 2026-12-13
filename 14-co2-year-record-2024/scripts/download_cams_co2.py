#!/usr/bin/env python
"""Download CAMS Global Greenhouse Gas forecasts: column-mean CO2 (XCO2).

Uses the daily 00 UTC analysis step (leadtime_hour=0) to build a continuous
field. XCO2 global mean ~ 423.9 ppm for 2024 -> matches the WMO headline and a
415-430 ppmv colorbar.

Usage:
    python download_cams_co2.py --mode test     # 2 days, 0.4deg, quick probe
    python download_cams_co2.py --mode year     # full 2024, daily
Adjust --grid / --cadence to trade size vs smoothness.
"""
import argparse
import os
import cdsapi

DATASET = "cams-global-greenhouse-gas-forecasts"
# XCO2 column-mean molar fraction (the quantity WMO reports as a global ppm).
VARIABLE = "co2_column_mean_molar_fraction"


def build_request(start, end, leadtimes):
    # Keys: date + leadtime_hour (init time 00 UTC). No server-side regrid is
    # offered, so data arrives native 0.1 deg and is regridded locally.
    return {
        "variable": [VARIABLE],
        "date": [f"{start}/{end}"],
        "leadtime_hour": leadtimes,
        "data_format": "netcdf_zip",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["test", "year"], default="test")
    ap.add_argument("--grid", type=float, default=0.4, help="degrees")
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(__file__), "..", "data"))
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    c = cdsapi.Client()

    # Archive coverage for XCO2 (leadtime 0): 2024-03-01 -> present.
    if args.mode == "test":
        start, end = "2024-03-01", "2024-03-01"
        leadtimes = ["0"]
        target = os.path.join(args.outdir, "cams_xco2_test_native.nc.zip")
    else:
        # Clean 12-month window spanning the record-2024 rise (max->min->max).
        start, end = "2024-03-01", "2025-02-28"
        leadtimes = ["0"]
        target = os.path.join(args.outdir, "cams_xco2_2024_daily_native.nc.zip")

    req = build_request(start, end, leadtimes)
    print("DATASET:", DATASET)
    print("REQUEST:", req)
    print("TARGET :", target)
    c.retrieve(DATASET, req, target)
    print("DONE ->", target)


if __name__ == "__main__":
    main()
