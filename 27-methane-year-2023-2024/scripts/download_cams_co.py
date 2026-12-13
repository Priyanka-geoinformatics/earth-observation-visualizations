"""
Download CAMS global atmospheric-composition FORECAST carbon monoxide (co),
Jun-Aug 2026 (Canada 2026 wildfire season), daily analysis (leadtime 0, 00 UTC),
troposphere pressure levels (1000-100 hPa), 0.4 deg, chunked by month.
Resumable. Output -> data_co/cams_co_YYYYMM.nc
"""
import os, sys, calendar, traceback
import cdsapi

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data_co"))
os.makedirs(OUT, exist_ok=True)

DATASET = "cams-global-atmospheric-composition-forecasts"
PLEVELS = ["1000","950","925","900","850","800","700","600","500","400","300","250","200","150","100"]
MONTHS = [(2025, 9), (2025, 10), (2025, 11), (2025, 12),
          (2026, 1), (2026, 2), (2026, 3), (2026, 4),
          (2026, 5), (2026, 6), (2026, 7), (2026, 8)]


def ok(path):
    if not os.path.exists(path) or os.path.getsize(path) < 50_000:
        return False
    try:
        import xarray as xr
        with xr.open_dataset(path) as ds:
            return "co" in ds.variables
    except Exception:
        return False


def main():
    c = cdsapi.Client()
    for y, m in MONTHS:
        tag = f"{y}{m:02d}"
        out = os.path.join(OUT, f"cams_co_{tag}.nc")
        if ok(out):
            print(f"[skip] {tag} ({os.path.getsize(out)/1e6:.1f} MB)", flush=True); continue
        last = calendar.monthrange(y, m)[1]
        req = {
            "variable": ["carbon_monoxide"],
            "pressure_level": PLEVELS,
            "date": f"{y}-{m:02d}-01/{y}-{m:02d}-{last:02d}",
            "time": ["00:00"],
            "leadtime_hour": ["0"],
            "type": ["forecast"],
            "data_format": "netcdf",
        }
        print(f"[get ] {tag} ({last} days x {len(PLEVELS)} levels)", flush=True)
        try:
            c.retrieve(DATASET, req, out)
            print(f"[done] {tag} -> {os.path.getsize(out)/1e6:.1f} MB", flush=True)
        except Exception:
            print(f"[FAIL] {tag}\n{traceback.format_exc()}", flush=True)

    files = sorted(f for f in os.listdir(OUT) if f.startswith("cams_co_") and f.endswith(".nc"))
    tot = sum(os.path.getsize(os.path.join(OUT, f)) for f in files)
    print(f"\nALL DONE: {len(files)}/{len(MONTHS)} months, {tot/1e9:.2f} GB", flush=True)
    for f in files:
        print("  ", f, f"{os.path.getsize(os.path.join(OUT,f))/1e6:.1f} MB", flush=True)


if __name__ == "__main__":
    main()
