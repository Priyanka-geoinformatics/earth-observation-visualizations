#!/usr/bin/env python
"""
Download SMAP JPL CAP Level-3 monthly Sea Surface Salinity (SSS) from NASA
PO.DAAC via earthaccess, for a span of years. One NetCDF per month per year
lands in data/ as raw_YYYY-MM.nc. A later step averages them by calendar month
into a 12-month climatology.

Product: SMAP_JPL_L3_SSS_CAP_MONTHLY_V5  (0.25 deg, var `smap_sss`, PSU)
Auth:    Earthdata login via ~/.netrc
"""
import os, re, pathlib, shutil, warnings
warnings.filterwarnings("ignore")
import earthaccess

ROOT  = pathlib.Path(__file__).resolve().parents[1]
DATA  = ROOT / "data"
DATA.mkdir(exist_ok=True)
SHORT = "SMAP_JPL_L3_SSS_CAP_MONTHLY_V5"
YEARS = range(2016, 2024)          # 2016-2023 inclusive -> 8-year climatology

def month_key(granule):
    """Pull YYYY-MM from a granule's native-id / temporal so we can dedupe."""
    try:
        t = granule["umm"]["TemporalExtent"]["RangeDateTime"]["BeginningDateTime"]
        return t[:7]
    except Exception:
        name = granule.data_links()[0].split("/")[-1]
        m = re.search(r"(\d{4})(\d{2})\d{2}", name)
        return f"{m.group(1)}-{m.group(2)}" if m else None

def main():
    earthaccess.login(strategy="netrc")
    seen = {}
    for y in YEARS:
        res = earthaccess.search_data(short_name=SHORT,
                                      temporal=(f"{y}-01-01", f"{y}-12-31"))
        print(f"{y}: {len(res)} granules", flush=True)
        # keep one granule per calendar month (first wins)
        for g in res:
            k = month_key(g)
            if k and k not in seen:
                seen[k] = g
    months = sorted(seen)
    print(f"unique months: {len(months)}  ({months[0]} .. {months[-1]})", flush=True)

    todo = [(k, seen[k]) for k in months if not (DATA / f"raw_{k}.nc").exists()]
    print(f"to download: {len(todo)}", flush=True)
    for k, g in todo:
        out = DATA / f"raw_{k}.nc"
        try:
            got = earthaccess.download([g], str(DATA / "_tmp"))
            shutil.move(got[0], out)
            print(f"  {k}  OK  {out.stat().st_size//1024} KiB", flush=True)
        except Exception as e:
            print(f"  {k}  FAIL {repr(e)[:90]}", flush=True)
    tmp = DATA / "_tmp"
    if tmp.exists():
        shutil.rmtree(tmp, ignore_errors=True)
    have = sorted(DATA.glob("raw_*.nc"))
    print(f"done. {len(have)} monthly files in data/", flush=True)

if __name__ == "__main__":
    main()
