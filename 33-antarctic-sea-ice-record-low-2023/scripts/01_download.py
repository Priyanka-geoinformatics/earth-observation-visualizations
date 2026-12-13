#!/usr/bin/env python
"""Download NSIDC-0051 v2 daily sea-ice concentration (Southern 25 km grid).

Two sets:
  actual : the 2022-23 melt season (monthly files Nov 2022 .. Mar 2023)
  clim   : 1991-2020 climatology, melt-season months only (Jan,Feb,Mar,Nov,Dec)
           used to build the 1991-2020 median ice edge.

Monthly files each contain every daily field for that month, so the whole
job is only ~155 small netCDFs.

Usage:
    python 01_download.py actual      # 5 files (fast; inspect first)
    python 01_download.py clim        # 150 files
    python 01_download.py all
"""
import sys, time, warnings
from pathlib import Path
import earthaccess

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent / "data"
SHORT, VER = "NSIDC-0051", "2"
BBOX = (-180, -90, 180, -40)          # Southern Hemisphere
CLIM_YEARS = range(1991, 2021)        # 1991-2020 WMO normal

def _search_dl(temporal, out):
    out.mkdir(parents=True, exist_ok=True)
    res = earthaccess.search_data(short_name=SHORT, version=VER,
                                  temporal=temporal, bounding_box=BBOX, count=2000)
    if not res:
        print(f"   (0 granules for {temporal})", flush=True)
        return []
    return earthaccess.download(res, str(out))

def get_actual():
    out = BASE / "actual"
    print("[actual] 2022-11 .. 2023-03", flush=True)
    files = _search_dl(("2022-11-01", "2023-03-15"), out)
    print(f"[actual] {len(files)} files -> {out}", flush=True)

def get_clim():
    out = BASE / "clim"
    total = 0
    for y in CLIM_YEARS:
        # melt-season months: Jan-Mar and Nov-Dec of each calendar year
        for span in ((f"{y}-01-01", f"{y}-03-31"), (f"{y}-11-01", f"{y}-12-31")):
            files = _search_dl(span, out)
            total += len(files)
        print(f"[clim] {y} done (running total {total})", flush=True)
    print(f"[clim] {total} files -> {out}", flush=True)

def main():
    keys = sys.argv[1:] or ["actual"]
    if "all" in keys:
        keys = ["actual", "clim"]
    earthaccess.login(strategy="netrc")
    t0 = time.time()
    if "actual" in keys:
        get_actual()
    if "clim" in keys:
        get_clim()
    print(f"ALL DONE in {time.time()-t0:.0f}s", flush=True)

if __name__ == "__main__":
    main()
