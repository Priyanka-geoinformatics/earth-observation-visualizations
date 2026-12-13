"""Download the full MERRA-2 M2I3NVASM daily files for the DANA window. No
processing. Resumable, per-file timeout, size-checked. Run to completion first.

  conda run -n melissa_viz python -I -u scripts/download_only.py
"""
import os, sys, subprocess, datetime as dt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
CK = "/tmp/urs_cookies"
os.makedirs(DATA, exist_ok=True)

DAYS = [dt.date(2024, 10, d) for d in (27, 28, 29, 30, 31)]
BASE = "https://data.gesdisc.earthdata.nasa.gov/data/MERRA2/M2I3NVASM.5.12.4"
MIN_OK = 2_000_000_000


def get(d):
    fn = f"MERRA2_400.inst3_3d_asm_Nv.{d:%Y%m%d}.nc4"
    dest = os.path.join(DATA, fn)
    if os.path.exists(dest) and os.path.getsize(dest) >= MIN_OK:
        print("HAVE", fn, os.path.getsize(dest) // 1_000_000, "MB", flush=True)
        return True
    url = f"{BASE}/{d:%Y}/{d:%m}/{fn}"
    print("GET ", fn, flush=True)
    r = subprocess.run(["curl", "-n", "-L", "-c", CK, "-b", CK, "-C", "-",
                        "--retry", "5", "--retry-delay", "5",
                        "--max-time", "1800", "-o", dest, url])
    ok = os.path.exists(dest) and os.path.getsize(dest) >= MIN_OK
    print("  ->", "OK" if ok else "FAIL", (os.path.getsize(dest) // 1_000_000 if os.path.exists(dest) else 0), "MB", flush=True)
    return ok


def main():
    bad = []
    for d in DAYS:
        if not get(d):
            bad.append(str(d))
    if bad:
        print("INCOMPLETE:", bad, flush=True); sys.exit(1)
    print("ALL DOWNLOADS COMPLETE", flush=True)


if __name__ == "__main__":
    main()
