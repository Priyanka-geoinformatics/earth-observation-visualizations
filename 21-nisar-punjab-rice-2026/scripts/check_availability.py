#!/usr/bin/env python
"""Query ASF for NISAR GCOV granules over the Punjab rice belt, 2026 season.

Read-only: lists what exists so we can plan the download. No files pulled.
"""
import asf_search as asf
from collections import defaultdict

# Central Punjab rice bowl (Ludhiana / Sangrur / Patiala / Ferozepur)
# WKT polygon, lon/lat.
BBOX_WKT = "POLYGON((74.6 29.9, 76.3 29.9, 76.3 31.3, 74.6 31.3, 74.6 29.9))"
START = "2026-06-01T00:00:00Z"
END   = "2026-11-23T23:59:59Z"

print("asf_search", asf.__version__)
print("Querying NISAR over Punjab rice belt, 2026-06-01 -> 2026-11-23 ...\n")

# Discover how NISAR is exposed in this asf_search build.
try:
    print("NISAR dataset constants:",
          [d for d in dir(asf.DATASET) if "NISAR" in d.upper()])
except Exception as e:
    print("DATASET introspection failed:", e)

results = None
for kwargs in (
    dict(dataset=asf.DATASET.NISAR),
    dict(platform="NISAR"),
):
    try:
        results = asf.geo_search(intersectsWith=BBOX_WKT, start=START, end=END,
                                 maxResults=2000, **kwargs)
        print(f"\nQuery {kwargs}: {len(results)} results")
        if len(results):
            break
    except Exception as e:
        print(f"Query {kwargs} failed: {e}")

if not results:
    print("\nNo results. NISAR may need a different query key in this build.")
    raise SystemExit(0)

# Summarize by product type / polarization / date.
by_ptype = defaultdict(int)
by_pol = defaultdict(int)
by_date = defaultdict(int)
gcov = []
for r in results:
    p = r.properties
    ptype = p.get("processingLevel") or p.get("productType") or "?"
    by_ptype[ptype] += 1
    pol = str(p.get("polarization"))
    by_pol[pol] += 1
    d = (p.get("startTime") or p.get("stopTime") or "")[:10]
    by_date[d] += 1
    name = (p.get("fileID") or p.get("sceneName") or "")
    if "GCOV" in name.upper() or "GCOV" in str(ptype).upper():
        gcov.append((d, pol, name))

print("\n--- product types ---")
for k, v in sorted(by_ptype.items(), key=lambda x: -x[1]):
    print(f"  {k:28s} {v}")
print("\n--- polarizations ---")
for k, v in sorted(by_pol.items(), key=lambda x: -x[1]):
    print(f"  {k:28s} {v}")

print(f"\n--- GCOV granules: {len(gcov)} ---")
for d, pol, name in sorted(gcov):
    print(f"  {d}  {pol:14s} {name}")

print("\n--- GCOV distinct dates ---")
gdates = sorted({g[0] for g in gcov})
print(" ", ", ".join(gdates) if gdates else "(none)")
