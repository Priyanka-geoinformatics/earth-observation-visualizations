#!/usr/bin/env python
"""
Download 6 years of NOAA S-NPP VIIRS science-quality monthly chlorophyll
(global 4km) from NOAA CoastWatch ERDDAP (no login). Variable: chlor_a,
dims [time][altitude=1][lat 4788][lon 9600]. 4x stride -> 1197x2400.
"""
import subprocess, pathlib, sys, time
ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"; DATA.mkdir(exist_ok=True)

YEARS  = range(2016, 2022)      # 2016..2021 -> 6 years
STRIDE = 4
BASE   = "https://coastwatch.noaa.gov/erddap/griddap/noaacwNPPVIIRSSQchlaMonthly.nc"

def url(y):
    sub = (f"chlor_a[({y}-01-01T00:00:00Z):({y}-12-31T00:00:00Z)][0]"
           f"[0:{STRIDE}:4787][0:{STRIDE}:9599]")
    return f"{BASE}?{sub}"

def fetch(y):
    out = DATA / f"raw_{y}.nc"
    if out.exists() and out.stat().st_size > 1_000_000:
        print(f"  have {out.name}", flush=True); return True
    for attempt in range(1, 6):
        print(f"  downloading VIIRS {y} (attempt {attempt}) ...", flush=True)
        r = subprocess.run(["curl", "-g", "-sS", "-L", "--max-time", "600",
                            "--retry", "4", "--retry-delay", "8", "--retry-all-errors",
                            "--connect-timeout", "30", "-o", str(out), url(y)])
        if r.returncode == 0 and out.exists() and out.stat().st_size > 1_000_000:
            print(f"  got {out.name}  {out.stat().st_size/1e6:.0f} MB", flush=True)
            return True
        out.unlink(missing_ok=True)
        time.sleep(12 * attempt)
    return False

ok = all(fetch(y) for y in YEARS)
sys.exit(0 if ok else "one or more VIIRS years failed")
