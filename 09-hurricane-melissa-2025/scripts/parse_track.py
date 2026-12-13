"""Parse the ATCF best-track (b-deck) for Hurricane Melissa into a clean CSV.
Run with: python -I scripts/parse_track.py   (reads downloaded data)
"""
import csv
import datetime as dt

SRC = "data/track/bal132025.dat"
OUT = "data/track/melissa_track.csv"


def saffir(vmax_kt):
    """Return (category_code, display_label) from max sustained wind in knots."""
    v = vmax_kt
    if v < 34:
        return "TD", "T"      # tropical depression
    if v < 64:
        return "TS", "T"      # tropical storm
    if v < 83:
        return "1", "1"
    if v < 96:
        return "2", "2"
    if v < 113:
        return "3", "3"
    if v < 137:
        return "4", "4"
    return "5", "5"


def parse_latlon(tok):
    """'140N' -> 14.0 ; '700W' -> -70.0"""
    tok = tok.strip()
    hemi = tok[-1]
    val = int(tok[:-1]) / 10.0
    if hemi in ("S", "W"):
        val = -val
    return val


rows = {}
with open(SRC) as f:
    for line in f:
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 11 or parts[4] != "BEST":
            continue
        tstr = parts[2]                 # YYYYMMDDHH
        t = dt.datetime.strptime(tstr, "%Y%m%d%H")
        lat = parse_latlon(parts[6])
        lon = parse_latlon(parts[7])
        vmax = int(parts[8]) if parts[8] else 0
        mslp = int(parts[9]) if parts[9] else 0
        # keep the record with the highest vmax per synoptic time (they repeat
        # once per wind-radius threshold 34/50/64)
        prev = rows.get(t)
        if prev is None or vmax > prev[2]:
            rows[t] = (lat, lon, vmax, mslp)

ordered = sorted(rows.items())
with open(OUT, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["time_utc", "lat", "lon", "vmax_kt", "mslp_mb", "cat", "label"])
    for t, (lat, lon, vmax, mslp) in ordered:
        cat, label = saffir(vmax)
        w.writerow([t.strftime("%Y-%m-%dT%H:%M"), f"{lat:.2f}", f"{lon:.2f}",
                    vmax, mslp, cat, label])

# quick summary
peak = max(ordered, key=lambda kv: kv[1][2])
print(f"parsed {len(ordered)} track points")
print(f"first: {ordered[0][0]}  last: {ordered[-1][0]}")
print(f"peak: {peak[1][2]} kt ({peak[1][2]*1.15078:.0f} mph), "
      f"mslp {peak[1][3]} mb at {peak[0]}  "
      f"lat {peak[1][0]:.1f} lon {peak[1][1]:.1f}")
print(f"wrote {OUT}")
