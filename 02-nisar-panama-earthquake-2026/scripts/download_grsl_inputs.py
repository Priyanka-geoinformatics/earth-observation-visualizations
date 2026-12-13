#!/usr/bin/env python3
"""Download the inputs for the NISAR Panama GRSL Letter.

Selects, from the ASF archive, exactly the products the revised plan needs, in
tiered groups so you fetch only what you want. DRY-RUN by default: it lists the
matched scenes and their sizes; add --download to actually fetch.

Groups
  s1        Sentinel-1 C-band comparison pair      ~8 GB  (ESSENTIAL)
              desc path 11  2026-09-28 / 2026-10-10   (twin of NISAR desc)
              asc  path 121 2026-10-05 / 2026-10-17   (C-band 3-D fallback)
  nisar_asc NISAR ascending GUNW for 3-D            ~3 GB
              asc path 4   2026-09-30 / 2026-10-12
              asc path 76  2026-10-05 / 2026-10-17
  offsets   NISAR desc path 141 pixel-offsets       ~2 GB
              GOFF 2026-09-27 / 2026-10-09  (near-fault slip where phase fails)
  rslc      NISAR desc path 141 RSLC (L1 reprocessing) ~LARGE, many GB
              2026-09-27 / 2026-10-09
  all       everything above

Auth: reads ~/.netrc (machine urs.earthdata.nasa.gov). Nothing is stored here.

Examples
  python3 scripts/download_grsl_inputs.py                 # dry-run, all groups
  python3 scripts/download_grsl_inputs.py --group s1      # dry-run, just S1
  python3 scripts/download_grsl_inputs.py --group s1 --download
  python3 scripts/download_grsl_inputs.py --group all --download
"""
import os, sys, argparse, netrc
import asf_search as asf

HERE = os.path.dirname(os.path.abspath(__file__))
DATADIR = os.path.join(os.path.dirname(HERE), "data")
WKT = "POLYGON((-81.5 7.0, -80.1 7.0, -80.1 8.3, -81.5 8.3, -81.5 7.0))"

# ---- group definitions -------------------------------------------------------
# Each spec: a label and a callable returning an ASFSearchResults.
def q_s1():
    r = asf.geo_search(platform=[asf.PLATFORM.SENTINEL1], intersectsWith=WKT,
                       start="2026-09-25", end="2026-10-20",
                       processingLevel=[asf.PRODUCT_TYPE.SLC],
                       beamMode=[asf.BEAMMODE.IW])
    keep = []
    for s in r:
        p = s.properties
        d = (p.get("startTime") or "")[:10]
        pair = ((p.get("flightDirection") == "DESCENDING" and p.get("pathNumber") == 11
                 and d in ("2026-09-28", "2026-10-10"))
                or (p.get("flightDirection") == "ASCENDING" and p.get("pathNumber") == 121
                    and d in ("2026-10-05", "2026-10-17")))
        if pair:
            keep.append(s)
    return keep

import re
_RES_RE = re.compile(r"_(\d{4})_[A-Z]{2,4}_")   # resolution token before the pol code

def _rank(name):
    """Higher is better. Prefer provisional PR over urgent-response UR, and the
    20 m-class resolution (2000/2005) over 40 m (4000/4005)."""
    pr = 1 if "_PR_" in name else 0
    m = _RES_RE.search(name)
    res20 = 1 if (m and m.group(1).startswith("2")) else 0
    return (pr, res20)

def _nisar(level, direction, path, dates):
    """Matched NISAR products, deduped to one per (date, frame): keeps all distinct
    along-track frames (needed for coverage) but collapses the PR/UR and 20 m/40 m
    duplicates, preferring PR and 20 m-class (see _rank)."""
    r = asf.search(dataset="NISAR", intersectsWith=WKT,
                   start="2026-09-20", end="2026-10-25", maxResults=5000)
    cand = {}
    for s in r:
        p = s.properties
        d = (p.get("startTime") or "")[:10]
        name = p.get("sceneName") or ""
        if not (p.get("processingLevel") == level and p.get("flightDirection") == direction
                and p.get("pathNumber") == path and d in dates):
            continue
        key = (d, p.get("frameNumber"))
        if key not in cand or _rank(name) > _rank(cand[key].properties.get("sceneName") or ""):
            cand[key] = s
    return list(cand.values())

def q_nisar_asc():
    return (_nisar("GUNW", "ASCENDING", 4,  ("2026-09-30", "2026-10-12"))
            + _nisar("GUNW", "ASCENDING", 76, ("2026-10-05", "2026-10-17")))

def q_offsets():
    return _nisar("GOFF", "DESCENDING", 141, ("2026-09-27", "2026-10-09"))

def q_rslc():
    return _nisar("RSLC", "DESCENDING", 141, ("2026-09-27", "2026-10-09"))

GROUPS = {
    "s1":        ("Sentinel-1 C-band comparison pair", "s1_cband",   q_s1),
    "nisar_asc": ("NISAR ascending GUNW (3-D)",        "nisar_asc",  q_nisar_asc),
    "offsets":   ("NISAR desc path 141 pixel-offsets", "nisar_goff", q_offsets),
    "rslc":      ("NISAR desc path 141 RSLC (L1)",     "nisar_rslc", q_rslc),
}
ORDER = ["s1", "nisar_asc", "offsets", "rslc"]

def session_from_netrc():
    try:
        auth = netrc.netrc().authenticators("urs.earthdata.nasa.gov")
    except Exception as e:
        sys.exit("Could not read ~/.netrc for urs.earthdata.nasa.gov: %s" % e)
    if not auth:
        sys.exit("No 'machine urs.earthdata.nasa.gov' entry in ~/.netrc")
    return asf.ASFSession().auth_with_creds(auth[0], auth[2])

def human(n):
    if not n: return "   ?   "
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024: return "%6.1f %s" % (n, u)
        n /= 1024
    return "%.1f PB" % n

def scene_bytes(p):
    """Total size in bytes. ASF gives an int (Sentinel-1) or a
    {filename: {bytes, format}} dict (NISAR multi-file products)."""
    b = p.get("bytes") or p.get("sizeInBytes") or 0
    if isinstance(b, dict):
        return sum((v.get("bytes") or 0) for v in b.values() if isinstance(v, dict))
    return b or 0

def main():
    ap = argparse.ArgumentParser(description="Download GRSL inputs (dry-run by default).")
    ap.add_argument("--group", default="all", choices=["all"] + ORDER,
                    help="which group to act on (default: all)")
    ap.add_argument("--download", action="store_true",
                    help="actually download (otherwise dry-run / list only)")
    args = ap.parse_args()

    groups = ORDER if args.group == "all" else [args.group]
    sess = session_from_netrc() if args.download else None
    grand = 0

    for g in groups:
        label, sub, fn = GROUPS[g]
        print("\n" + "=" * 72)
        print("GROUP %-9s  %s" % (g, label))
        print("=" * 72)
        try:
            res = fn()
        except Exception as e:
            print("  query failed:", e); continue
        if not res:
            print("  (no matching products found)"); continue
        tot = 0
        for s in res:
            p = s.properties
            b = scene_bytes(p)
            tot += b
            print("  %s  %-6s path %-4s %-5s  %s"
                  % ((p.get("startTime") or "")[:10], p.get("flightDirection", "?")[:4],
                     p.get("pathNumber"), p.get("processingLevel", ""), human(b)))
            print("       %s" % (p.get("sceneName") or p.get("fileName")))
        grand += tot
        print("  --- %d products, ~%s ---" % (len(res), human(tot)))
        if args.download:
            dest = os.path.join(DATADIR, sub)
            os.makedirs(dest, exist_ok=True)
            print("  downloading -> %s" % dest)
            asf.ASFSearchResults(res).download(path=dest, session=sess, processes=2)

    print("\n" + "=" * 72)
    print("TOTAL across selected groups: ~%s" % human(grand))
    if not args.download:
        print("Dry-run only. Re-run with --download to fetch (and --group to narrow).")

if __name__ == "__main__":
    main()
