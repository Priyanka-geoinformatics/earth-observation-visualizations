"""Parse the IBTrACS best-track for Cyclone Freddy (2023) into a clean CSV
matching the Melissa pipeline's schema (time_utc,lat,lon,vmax_kt,mslp_mb,cat,label).

Freddy is a Southern-Hemisphere storm, so it is not in the Atlantic ATCF b-deck
format. We read the IBTrACS South-Indian basin CSV and pull the FREDDY rows.

Run with:  python -I scripts/parse_track.py   (reads downloaded data)
"""
import csv
import datetime as dt

SRC = "data/track/ibtracs_si.csv"
OUT = "data/track/freddy_track.csv"
NAME = "FREDDY"
SEASON = "2023"                         # disambiguate from the 2009 FREDDY


def saffir(vmax_kt):
    """Return (category_code, display_label) from max sustained wind in knots.
    Labels mirror the Melissa build: T for TD/TS, 1-5 for hurricane/cyclone cats."""
    v = vmax_kt
    if v < 34:
        return "TD", "T"
    if v < 64:
        return "TS", "T"
    if v < 83:
        return "1", "1"
    if v < 96:
        return "2", "2"
    if v < 113:
        return "3", "3"
    if v < 137:
        return "4", "4"
    return "5", "5"


def fnum(tok):
    tok = (tok or "").strip()
    if tok in ("", " ", "NaN", "nan"):
        return None
    try:
        return float(tok)
    except ValueError:
        return None


rows = {}
with open(SRC, newline="") as f:
    r = csv.reader(f)
    header = next(r)
    _units = next(r)                       # IBTrACS second line is units
    col = {name: i for i, name in enumerate(header)}
    iname = col["NAME"]
    iseason = col["SEASON"]
    itime = col["ISO_TIME"]
    ilat = col["LAT"]
    ilon = col["LON"]
    # prefer the US-agency 1-min wind (Saffir-Simpson basis); fall back to WMO
    iuwind = col.get("USA_WIND")
    iwwind = col.get("WMO_WIND")
    iupres = col.get("USA_PRES")
    iwpres = col.get("WMO_PRES")
    for parts in r:
        if parts[iname].strip().upper() != NAME:
            continue
        if parts[iseason].strip() != SEASON:
            continue
        t = dt.datetime.strptime(parts[itime].strip(), "%Y-%m-%d %H:%M:%S")
        lat = fnum(parts[ilat])
        lon = fnum(parts[ilon])
        if lat is None or lon is None:
            continue
        vmax = fnum(parts[iuwind]) if iuwind is not None else None
        if vmax is None and iwwind is not None:
            vmax = fnum(parts[iwwind])
        vmax = int(vmax) if vmax is not None else 0
        mslp = fnum(parts[iupres]) if iupres is not None else None
        if mslp is None and iwpres is not None:
            mslp = fnum(parts[iwpres])
        mslp = int(mslp) if mslp is not None else 0
        prev = rows.get(t)
        if prev is None or vmax > prev[2]:
            rows[t] = (lat, lon, vmax, mslp)

ordered = sorted(rows.items())
if not ordered:
    raise SystemExit(f"No {NAME} rows found in {SRC}")

with open(OUT, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["time_utc", "lat", "lon", "vmax_kt", "mslp_mb", "cat", "label"])
    for t, (lat, lon, vmax, mslp) in ordered:
        cat, label = saffir(vmax)
        w.writerow([t.strftime("%Y-%m-%dT%H:%M"), f"{lat:.2f}", f"{lon:.2f}",
                    vmax, mslp, cat, label])

peak = max(ordered, key=lambda kv: kv[1][2])
lons = [v[1] for _, v in ordered]
lats = [v[0] for _, v in ordered]
print(f"parsed {len(ordered)} track points")
print(f"first: {ordered[0][0]}  last: {ordered[-1][0]}")
print(f"lon range: {min(lons):.1f} .. {max(lons):.1f}   lat range: {min(lats):.1f} .. {max(lats):.1f}")
print(f"peak: {peak[1][2]} kt ({peak[1][2]*1.15078:.0f} mph), mslp {peak[1][3]} mb "
      f"at {peak[0]}  lat {peak[1][0]:.1f} lon {peak[1][1]:.1f}")
print(f"wrote {OUT}")
