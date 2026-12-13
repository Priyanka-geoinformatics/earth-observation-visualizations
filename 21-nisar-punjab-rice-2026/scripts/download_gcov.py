#!/usr/bin/env python
"""Download the NISAR GCOV time-series stack over the Punjab rice belt.

One consistent track + frame so every granule shares the same geocoded grid
(pixels align across dates -> a clean per-pixel time series, no co-registration).

Chosen stack: DESCENDING track 135, frame 073, 12-day repeat,
2026-09-15 -> 2026-11-14 (6 dates) -> rice peak / senescence / harvest / bare.

Usage:
  python -I scripts/download_gcov.py --dry-run   # list granules + sizes only
  python -I scripts/download_gcov.py             # download into data/
"""
import argparse
import os
import sys
import asf_search as asf

# ---- CONFIG ---------------------------------------------------------------
BBOX_WKT = "POLYGON((74.6 29.9, 76.3 29.9, 76.3 31.3, 74.6 31.3, 74.6 29.9))"
START = "2026-09-10T00:00:00Z"
END   = "2026-11-15T23:59:59Z"
TRACK = "135"      # relative orbit / path
FRAME = "073"      # frame number
DIRECTION = "D"    # D descending, A ascending
OUTDIR = os.path.join(os.path.dirname(__file__), "..", "data")
# ---------------------------------------------------------------------------


def want(name: str) -> bool:
    """Keep GCOV granules on our track/frame/direction, Frequency A, HH+HV."""
    if "GCOV" not in name:
        return False
    # NISAR_L2_{PR|UR}_GCOV_{cycle}_{track}_{D|A}_{frame}_{mode}_{pol}_{freq}_...
    # NISAR L2 PR GCOV {cycle} {track} {D|A} {frame} {mode} {pol} {freq} {t0} ...
    parts = name.split("_")
    try:
        track = parts[5]
        direction = parts[6]
        frame = parts[7]
        pol = parts[9]
        freq = parts[10]
    except IndexError:
        return False
    if track != TRACK or direction != DIRECTION or frame != FRAME:
        return False
    if freq != "A":
        return False
    # DHDH (dual HH/HV) or QPDH (quad, incl HH/HV) both carry HH+HV.
    if pol not in ("DHDH", "QPDH"):
        return False
    # Prefer Provisional (PR) over Urgent (UR) duplicates; dedup later.
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    os.makedirs(OUTDIR, exist_ok=True)
    print(f"asf_search {asf.__version__}")
    print(f"Searching NISAR GCOV, track {TRACK} frame {FRAME} {DIRECTION}, "
          f"{START[:10]} -> {END[:10]} ...")
    results = asf.geo_search(platform="NISAR", intersectsWith=BBOX_WKT,
                             start=START, end=END, maxResults=2000)

    keep = {}
    for r in results:
        name = r.properties.get("fileID") or r.properties.get("sceneName") or ""
        if not want(name):
            continue
        # date = first 2026xxxxTxxxxxx timestamp token
        date = next((t[:8] for t in name.split("_")
                     if t.startswith("2026") and "T" in t), "00000000")
        tier = name.split("_")[2]  # PR or UR
        key = date
        # Prefer PR; if only UR exists for a date keep UR.
        if key not in keep or (keep[key][1] == "UR" and tier == "PR"):
            keep[key] = (r, tier, name)

    stack = [keep[k] for k in sorted(keep)]
    total = 0
    print(f"\n{len(stack)} granules in stack:")
    for r, tier, name in stack:
        b = r.properties.get("bytes") or 0
        total += b
        d = next((t[:8] for t in name.split("_") if t.startswith("2026")
                  and "T" in t), "????????")
        print(f"  {d}  {tier}  {b/1e9:6.2f} GB  {name}")
    print(f"\nTotal download: {total/1e9:.2f} GB into {os.path.abspath(OUTDIR)}")

    if args.dry_run:
        print("\n[dry-run] nothing downloaded.")
        return

    print("\nDownloading (Earthdata creds from ~/.netrc) ...")
    session = asf.ASFSession()  # uses ~/.netrc
    for r, tier, name in stack:
        out = os.path.join(OUTDIR, name + ".h5")
        if os.path.exists(out) and os.path.getsize(out) > 0:
            print(f"  skip (exists): {os.path.basename(out)}")
            continue
        print(f"  downloading {name} ...")
        r.download(path=OUTDIR, session=session)
    print("done.")


if __name__ == "__main__":
    main()
