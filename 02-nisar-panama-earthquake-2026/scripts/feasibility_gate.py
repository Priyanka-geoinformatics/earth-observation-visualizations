#!/usr/bin/env python3
"""Feasibility gate for the NISAR Panama GRSL Letter.

Checks, over the Azuero-Sona frame, whether the four things the paper needs exist:
  1. a Sentinel-1 C-band pair spanning the 2026-10-09 mainshock  (-> L vs C comparison)
  2. a NISAR ASCENDING pass over the frame                       (-> 3-D decomposition)
  3. (manual note) GNSS near the fault                          (-> referencing fix)
  4. (manual note) USGS finite-fault                            (-> independent Mw)

Read-only ASF archive queries. Needs ~/.netrc Earthdata creds only for NISAR auth,
but searches are public. Prints a compact report; writes feasibility_report.json.
"""
import json, datetime as dt
import asf_search as asf

# Frame AOI (lon/lat) from the published LOS figure, padded a little.
WKT = "POLYGON((-81.5 7.0, -80.1 7.0, -80.1 8.3, -81.5 8.3, -81.5 7.0))"
EVENT = dt.datetime(2026, 10, 9)
WIN_START = "2026-08-01"
WIN_END   = "2026-11-01"

report = {}

def span_days(s):
    return (s.properties.get("stopTime") or s.properties.get("startTime"))

# ---------------------------------------------------------------- 1. Sentinel-1
print("=" * 70)
print("[1] SENTINEL-1 C-band over the frame, %s .. %s" % (WIN_START, WIN_END))
print("=" * 70)
try:
    s1 = asf.geo_search(
        platform=[asf.PLATFORM.SENTINEL1],
        intersectsWith=WKT,
        start=WIN_START, end=WIN_END,
        processingLevel=[asf.PRODUCT_TYPE.SLC],
        beamMode=[asf.BEAMMODE.IW],
    )
    rows = []
    for s in s1:
        p = s.properties
        rows.append((p["startTime"][:10], p.get("flightDirection"), p.get("pathNumber"),
                     p.get("frameNumber"), p.get("polarization"), p["sceneName"]))
    rows.sort()
    print("  %d IW SLC scenes found" % len(rows))
    # group by (direction, path) to see which tracks cover the frame
    tracks = {}
    for d, fdir, path, frame, pol, name in rows:
        tracks.setdefault((fdir, path), []).append(d)
    for (fdir, path), ds in sorted(tracks.items()):
        ds = sorted(set(ds))
        has_pre = any(x < "2026-10-09" for x in ds)
        has_post = any(x >= "2026-10-09" for x in ds)
        flag = "  <-- SPANS EVENT" if (has_pre and has_post) else ""
        print("   %s path %-4s : %2d acq  %s%s" % (fdir, path, len(ds), ds, flag))
    report["sentinel1"] = {"n_scenes": len(rows),
                           "tracks": {f"{k[0]}_path{k[1]}": sorted(set(v)) for k, v in tracks.items()}}
except Exception as e:
    print("  ERROR:", e)
    report["sentinel1"] = {"error": str(e)}

# ---------------------------------------------------------------- 2. NISAR ascending
print()
print("=" * 70)
print("[2] NISAR passes over the frame (looking for an ASCENDING pass)")
print("=" * 70)
found = False
for dataset_try in ("NISAR",):
    try:
        n = asf.search(dataset=dataset_try, intersectsWith=WKT,
                       start=WIN_START, end=WIN_END, maxResults=2000)
        found = True
        rows = {}
        for s in n:
            p = s.properties
            key = (p.get("flightDirection"), p.get("pathNumber"))
            rows.setdefault(key, set()).add(p.get("startTime", "")[:10])
        print("  %d NISAR products" % len(n))
        asc = False
        for (fdir, path), ds in sorted(rows.items()):
            if fdir == "ASCENDING":
                asc = True
            print("   %-11s path %-5s : %2d dates  %s" % (fdir, path, len(ds), sorted(ds)))
        print("  ASCENDING pass available:", asc)
        report["nisar"] = {"ascending_available": asc,
                           "tracks": {f"{k[0]}_path{k[1]}": sorted(v) for k, v in rows.items()}}
        break
    except Exception as e:
        print("  (dataset=%s failed: %s)" % (dataset_try, e))
if not found:
    report["nisar"] = {"error": "NISAR dataset query failed"}

json.dump(report, open("feasibility_report.json", "w"), indent=2)
print()
print("wrote feasibility_report.json")
print()
print("MANUAL (I will fetch separately):")
print("  [3] GNSS near 7.5N 80.8W  -> UNAVCO/EarthScope, COCONet, Nevada Geodetic Lab")
print("  [4] USGS finite-fault     -> earthquake.usgs.gov event page, Mw/mechanism")
