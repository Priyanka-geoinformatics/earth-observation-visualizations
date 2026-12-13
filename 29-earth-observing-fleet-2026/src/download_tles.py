#!/usr/bin/env python3
"""Download current TLEs for NASA's 2026 core Earth-observing free-flyer fleet.

Single bulk request to CelesTrak's active-satellite catalog (respectful of their
rate guidance), then filter locally to our curated fleet by NORAD catalog number.
NISAR (launched 2025) is resolved by name as a fallback in case its ID drifts.

Writes:
  data/fleet_tles.txt   -- 3LE (name + 2 lines) for each found satellite
  data/fleet.json       -- manifest: name, full_name, norad_id, epoch, found

Run (from project root):
  python src/download_tles.py
"""
import json
import os
import sys
import urllib.request
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
os.makedirs(DATA, exist_ok=True)

# NASA core free-flyer Earth-observing fleet (as of 2026), by NORAD catalog number.
# full_name is the spelled-out expansion for legends/end-cards.
FLEET = [
    (25994, "Terra",        "Terra (EOS AM-1)"),
    (27424, "Aqua",         "Aqua (EOS PM-1)"),
    (28376, "Aura",         "Aura (EOS CH-1)"),
    (37849, "Suomi NPP",    "Suomi National Polar-orbiting Partnership"),
    (39084, "Landsat 8",    "Landsat 8"),
    (49260, "Landsat 9",    "Landsat 9"),
    (40376, "SMAP",         "Soil Moisture Active Passive"),
    (39574, "GPM Core",     "Global Precipitation Measurement Core Observatory"),
    (40059, "OCO-2",        "Orbiting Carbon Observatory-2"),
    (43613, "ICESat-2",     "Ice, Cloud and land Elevation Satellite-2"),
    (43476, "GRACE-FO 1",   "Gravity Recovery and Climate Experiment Follow-On 1"),
    (43477, "GRACE-FO 2",   "Gravity Recovery and Climate Experiment Follow-On 2"),
    (41240, "Jason-3",      "Jason-3"),
    (54754, "SWOT",         "Surface Water and Ocean Topography"),
    (58928, "PACE",         "Plankton, Aerosol, Cloud, ocean Ecosystem"),
]
# Resolved by name (catalog number verified at download time)
BY_NAME = [
    ("NISAR", "NISAR", "NASA-ISRO Synthetic Aperture Radar"),
]

ACTIVE_URL = "https://celestrak.org/NORAD/elements/gp.php?GROUP=active&FORMAT=3LE"
NAME_URL = "https://celestrak.org/NORAD/elements/gp.php?NAME={}&FORMAT=3LE"
UA = {"User-Agent": "earth-fleet-viz/1.0 (research visualization)"}


def fetch(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode("utf-8", "replace")


def parse_3le(text):
    """Return {norad_id:int -> (name, l1, l2)} and {name_upper -> (...)}."""
    lines = [ln.rstrip() for ln in text.splitlines() if ln.strip()]
    by_id, by_name = {}, {}
    for i in range(0, len(lines) - 2, 3):
        name = lines[i].lstrip("0 ").strip()
        l1, l2 = lines[i + 1], lines[i + 2]
        if not (l1.startswith("1 ") and l2.startswith("2 ")):
            continue
        try:
            nid = int(l1[2:7])
        except ValueError:
            continue
        by_id[nid] = (name, l1, l2)
        by_name[name.upper()] = (nid, name, l1, l2)
    return by_id, by_name


def epoch_of(l1):
    """Decode TLE epoch (cols 19-32) to ISO string."""
    try:
        yy = int(l1[18:20]); doy = float(l1[20:32])
        year = 2000 + yy if yy < 57 else 1900 + yy
        from datetime import timedelta
        dt = datetime(year, 1, 1, tzinfo=timezone.utc) + timedelta(days=doy - 1)
        return dt.isoformat()
    except Exception:
        return None


def main():
    print("Fetching CelesTrak active catalog (one request)...", flush=True)
    by_id, by_name = parse_3le(fetch(ACTIVE_URL))
    print(f"  catalog parsed: {len(by_id)} active objects", flush=True)

    out_tle, manifest = [], []
    for nid, name, full in FLEET:
        rec = by_id.get(nid)
        if rec:
            cat_name, l1, l2 = rec
            out_tle.append(f"{name}\n{l1}\n{l2}")
            manifest.append(dict(name=name, full_name=full, norad_id=nid,
                                 catalog_name=cat_name, epoch=epoch_of(l1), found=True))
            print(f"  [ok] {name:12s} NORAD {nid}  ({cat_name})", flush=True)
        else:
            manifest.append(dict(name=name, full_name=full, norad_id=nid, found=False))
            print(f"  [MISS] {name:12s} NORAD {nid} not in active catalog", flush=True)

    for query, name, full in BY_NAME:
        hit = None
        for key, val in by_name.items():
            if query.upper() in key:
                hit = val
                break
        if hit:
            nid, cat_name, l1, l2 = hit
            out_tle.append(f"{name}\n{l1}\n{l2}")
            manifest.append(dict(name=name, full_name=full, norad_id=nid,
                                 catalog_name=cat_name, epoch=epoch_of(l1), found=True))
            print(f"  [ok] {name:12s} NORAD {nid}  ({cat_name}) [by name]", flush=True)
        else:
            manifest.append(dict(name=name, full_name=full, norad_id=None, found=False))
            print(f"  [MISS] {name:12s} not found by name '{query}'", flush=True)

    with open(os.path.join(DATA, "fleet_tles.txt"), "w") as f:
        f.write("\n".join(out_tle) + "\n")
    with open(os.path.join(DATA, "fleet.json"), "w") as f:
        json.dump(dict(retrieved=datetime.now(timezone.utc).isoformat(),
                       satellites=manifest), f, indent=2)

    n_ok = sum(1 for m in manifest if m.get("found"))
    print(f"\nWrote {n_ok}/{len(manifest)} satellites to data/fleet_tles.txt", flush=True)
    missing = [m["name"] for m in manifest if not m.get("found")]
    if missing:
        print("Missing:", ", ".join(missing), flush=True)


if __name__ == "__main__":
    main()
