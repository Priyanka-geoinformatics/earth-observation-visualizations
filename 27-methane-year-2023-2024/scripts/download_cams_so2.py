"""
Download CAMS global atmospheric-composition FORECAST sulphur dioxide (so2) for
the Hayli Gubbi (Ethiopia) eruption of 23 Nov 2025 and the plume's transport
across Asia. 6-hourly via forecast leadtime hours (0/6/12/18 UTC from the 00Z
init each day), 15 pressure levels (1000-100 hPa), 0.4 deg. Chunked ~4 days,
resumable. Output -> data_so2/raw/cams_so2_<start>_<end>.nc
"""
import os, sys, datetime as dt, traceback
import cdsapi

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data_so2", "raw"))
os.makedirs(OUT, exist_ok=True)

DATASET = "cams-global-atmospheric-composition-forecasts"
PLEVELS = ["1000","950","925","900","850","800","700","600","500","400","300","250","200","150","100"]
LEADTIMES = ["0", "6", "12", "18"]          # -> 6-hourly valid times each day

D0 = dt.date(2025, 11, 21)                   # ~2 days before eruption (baseline)
D1 = dt.date(2025, 12, 6)                    # ~2 weeks of plume transport
CHUNK_DAYS = 4


def chunks():
    d = D0
    while d <= D1:
        e = min(d + dt.timedelta(days=CHUNK_DAYS - 1), D1)
        yield d, e
        d = e + dt.timedelta(days=1)


def ok(path):
    if not os.path.exists(path) or os.path.getsize(path) < 50_000:
        return False
    try:
        import xarray as xr
        with xr.open_dataset(path) as ds:
            return "so2" in ds.variables
    except Exception:
        return False


def main():
    c = cdsapi.Client()
    for d, e in chunks():
        tag = f"{d:%Y%m%d}_{e:%Y%m%d}"
        out = os.path.join(OUT, f"cams_so2_{tag}.nc")
        if ok(out):
            print(f"[skip] {tag} ({os.path.getsize(out)/1e6:.1f} MB)", flush=True); continue
        req = {
            "variable": ["sulphur_dioxide"],
            "pressure_level": PLEVELS,
            "date": f"{d:%Y-%m-%d}/{e:%Y-%m-%d}",
            "time": ["00:00"],
            "leadtime_hour": LEADTIMES,
            "type": ["forecast"],
            "data_format": "netcdf",
        }
        ndays = (e - d).days + 1
        print(f"[get ] {tag} ({ndays} days x {len(LEADTIMES)} leadtimes x {len(PLEVELS)} levels)", flush=True)
        try:
            c.retrieve(DATASET, req, out)
            print(f"[done] {tag} -> {os.path.getsize(out)/1e6:.1f} MB", flush=True)
        except Exception:
            print(f"[FAIL] {tag}\n{traceback.format_exc()}", flush=True)

    files = sorted(f for f in os.listdir(OUT) if f.startswith("cams_so2_") and f.endswith(".nc"))
    tot = sum(os.path.getsize(os.path.join(OUT, f)) for f in files)
    print(f"\nALL DONE: {len(files)} chunks, {tot/1e9:.2f} GB", flush=True)
    for f in files:
        print("  ", f, f"{os.path.getsize(os.path.join(OUT,f))/1e6:.1f} MB", flush=True)


if __name__ == "__main__":
    main()
