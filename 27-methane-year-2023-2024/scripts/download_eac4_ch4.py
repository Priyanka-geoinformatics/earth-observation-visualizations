"""
Download CAMS EAC4 3D methane (ch4_c, 'Methane (chemistry)') for Sep 2023 - Aug 2024.
Daily (12:00 UTC), all 25 pressure levels, native 0.75 deg, chunked by month.
~365 daily frames (interpolated for smoothness at render time). Resumable:
skips months whose .nc already exists and opens cleanly.
"""
import os, sys, calendar, traceback
import cdsapi

OUT = os.path.join(os.path.dirname(__file__), "..", "data")
OUT = os.path.abspath(OUT)
os.makedirs(OUT, exist_ok=True)

DATASET = "cams-global-reanalysis-eac4"
PRESSURE_LEVELS = ["1","2","3","5","7","10","20","30","50","70","100","150","200",
                   "250","300","400","500","600","700","800","850","900","925","950","1000"]
TIMES = ["12:00"]  # daily (lighter)

# (year, month) list Sep 2023 .. Aug 2024
MONTHS = [(2023,9),(2023,10),(2023,11),(2023,12),
          (2024,1),(2024,2),(2024,3),(2024,4),(2024,5),(2024,6),(2024,7),(2024,8)]


def ok(path):
    if not os.path.exists(path) or os.path.getsize(path) < 50_000:
        return False
    try:
        import xarray as xr
        with xr.open_dataset(path) as ds:
            return "ch4_c" in ds.variables and ds.sizes.get("valid_time", 0) > 0
    except Exception:
        return False


def main():
    c = cdsapi.Client()
    for y, m in MONTHS:
        tag = f"{y}{m:02d}"
        out = os.path.join(OUT, f"eac4_ch4_{tag}.nc")
        if ok(out):
            print(f"[skip] {tag} already present ({os.path.getsize(out)/1e6:.1f} MB)", flush=True)
            continue
        last = calendar.monthrange(y, m)[1]
        req = {
            "variable": ["methane_chemistry"],
            "pressure_level": PRESSURE_LEVELS,
            "date": f"{y}-{m:02d}-01/{y}-{m:02d}-{last:02d}",
            "time": TIMES,
            "data_format": "netcdf",
        }
        print(f"[get ] {tag}  ({last} days x {len(TIMES)} times x {len(PRESSURE_LEVELS)} levels)", flush=True)
        try:
            c.retrieve(DATASET, req, out)
            print(f"[done] {tag} -> {os.path.getsize(out)/1e6:.1f} MB", flush=True)
        except Exception:
            print(f"[FAIL] {tag}\n{traceback.format_exc()}", flush=True)

    present = sorted(f for f in os.listdir(OUT) if f.startswith("eac4_ch4_") and f.endswith(".nc"))
    total = sum(os.path.getsize(os.path.join(OUT, f)) for f in present)
    print(f"\nALL DONE: {len(present)}/12 months, {total/1e9:.2f} GB total", flush=True)
    for f in present:
        print("  ", f, f"{os.path.getsize(os.path.join(OUT,f))/1e6:.1f} MB", flush=True)


if __name__ == "__main__":
    main()
