#!/usr/bin/env python
"""Patiently retry downloading the missing years (PFEG node is intermittently down).
Capped at ~30 min. Exit 0 only when all target years are present."""
import subprocess, pathlib, time, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
WANT = [2019, 2020, 2021]
STRIDE = 4
BASE = "https://coastwatch.pfeg.noaa.gov/erddap/griddap/erdMH1chlamday.nc"
DEADLINE = time.time() + 1800   # 30 minutes

def url(y):
    sub = (f"chlorophyll[({y}-01-01T00:00:00Z):({y}-12-31T00:00:00Z)]"
           f"[0:{STRIDE}:4319][0:{STRIDE}:8639]")
    return f"{BASE}?{sub}"

def have(y):
    f = DATA / f"raw_{y}.nc"
    return f.exists() and f.stat().st_size > 1_000_000

rnd = 0
while time.time() < DEADLINE:
    rnd += 1
    missing = [y for y in WANT if not have(y)]
    if not missing:
        print("all years present", flush=True); sys.exit(0)
    print(f"round {rnd}: missing {missing}", flush=True)
    for y in missing:
        out = DATA / f"raw_{y}.nc"
        r = subprocess.run(["curl", "-g", "-sS", "-L", "--max-time", "600",
                            "--retry", "2", "--retry-delay", "10", "--retry-all-errors",
                            "--connect-timeout", "25", "-o", str(out), url(y)])
        if r.returncode == 0 and out.exists() and out.stat().st_size > 1_000_000:
            print(f"  got {y}  {out.stat().st_size/1e6:.0f} MB", flush=True)
        else:
            out.unlink(missing_ok=True)
            print(f"  {y} not yet", flush=True)
    if [y for y in WANT if not have(y)]:
        time.sleep(90)

missing = [y for y in WANT if not have(y)]
if missing:
    sys.exit(f"gave up: still missing {missing} after 30 min")
print("all years present", flush=True)
