#!/usr/bin/env python
"""Parallel monthly CAMS XCO2 download (fallback to the single big request).

Splits 2024-03 .. 2025-02 into 12 monthly requests submitted concurrently.
Small requests schedule/complete much faster on ADS. Resumable: skips months
whose .nc.zip already exists.

Usage:  python download_cams_monthly.py [--workers 6]
"""
import argparse
import calendar
import os
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

import cdsapi

DATASET = "cams-global-greenhouse-gas-forecasts"
VARIABLE = "co2_column_mean_molar_fraction"
MONTHS = [(2024, m) for m in range(3, 13)] + [(2025, 1), (2025, 2)]
OUTDIR = os.path.join(os.path.dirname(__file__), "..", "data", "monthly")


def fetch(year, month):
    tag = f"{year}{month:02d}"
    target = os.path.join(OUTDIR, f"cams_xco2_{tag}.nc.zip")
    if os.path.exists(target) and os.path.getsize(target) > 10000:
        return tag, "exists"
    last = calendar.monthrange(year, month)[1]
    start = f"{year}-{month:02d}-01"
    end = f"{year}-{month:02d}-{last:02d}"
    req = {
        "variable": [VARIABLE],
        "date": [f"{start}/{end}"],
        "leadtime_hour": ["0"],
        "data_format": "netcdf_zip",
    }
    c = cdsapi.Client(quiet=True, wait_until_complete=True)
    c.retrieve(DATASET, req, target)
    return tag, "done"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)

    print(f"submitting {len(MONTHS)} monthly requests, {args.workers} at a time")
    results = {}
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(fetch, y, m): (y, m) for y, m in MONTHS}
        for fut in as_completed(futs):
            y, m = futs[fut]
            try:
                tag, status = fut.result()
                print(f"  {tag}: {status}", flush=True)
            except Exception as e:
                print(f"  {y}{m:02d}: ERROR {type(e).__name__}: {e}", flush=True)
    # summary
    got = sorted(f for f in os.listdir(OUTDIR) if f.endswith(".nc.zip"))
    print(f"MONTHLY_COMPLETE: {len(got)}/{len(MONTHS)} files")
    for g in got:
        print("   ", g, os.path.getsize(os.path.join(OUTDIR, g)))
    if len(got) < len(MONTHS):
        sys.exit(2)


if __name__ == "__main__":
    main()
