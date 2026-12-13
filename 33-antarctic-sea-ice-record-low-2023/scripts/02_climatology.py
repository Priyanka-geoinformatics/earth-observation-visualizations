#!/usr/bin/env python
"""Build the time series + median-edge fields the renderer needs.

Outputs data/series.npz with:
  dates          : list of ISO date strings (the 2022-23 melt-season window)
  act_extent     : 2023 daily sea-ice extent (10^6 km^2)
  clim_med/lo/hi : 1991-2020 median and min/max extent for the same calendar day
  edge_med       : (ndate, ny, nx) bool, the 1991-2020 median ice edge mask
                   (median concentration >= 15%) for each calendar day
  x, y           : grid coordinates (metres, EPSG:3976)
"""
import sys, datetime as dt
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from sic_common import daily_files, read_conc, grid_xy, extent_km2, EDGE

BASE = Path(__file__).resolve().parent.parent / "data"
M = 1e6

def main():
    act = daily_files(BASE / "actual")
    clim = daily_files(BASE / "clim")
    if not act or not clim:
        sys.exit(f"missing data: actual={len(act)} clim={len(clim)}")

    dates = sorted(act)                       # 2022-11-01 .. 2023-03-15
    x, y = grid_xy(act[dates[0]])

    # index climatology by (month, day)
    clim_by_md = {}
    for d, p in clim.items():
        clim_by_md.setdefault((d.month, d.day), []).append(p)

    act_extent, clim_med, clim_lo, clim_hi = [], [], [], []
    edge_med = np.zeros((len(dates), len(y), len(x)), dtype=bool)

    for i, d in enumerate(dates):
        act_extent.append(extent_km2(read_conc(act[d])) / M)

        paths = clim_by_md.get((d.month, d.day), [])
        if not paths:
            clim_med.append(np.nan); clim_lo.append(np.nan); clim_hi.append(np.nan)
            continue
        stack = np.stack([read_conc(p) for p in paths])      # (years, ny, nx)
        med = np.nanmedian(stack, axis=0)
        edge_med[i] = med >= EDGE
        ext = np.array([extent_km2(stack[j]) / M for j in range(stack.shape[0])])
        clim_med.append(float(np.median(ext)))
        clim_lo.append(float(np.min(ext)))
        clim_hi.append(float(np.max(ext)))
        if i % 20 == 0:
            print(f"  {d}  2023={act_extent[-1]:.2f}  clim_med={clim_med[-1]:.2f} "
                  f"({len(paths)} yrs)", flush=True)

    out = BASE / "series.npz"
    np.savez_compressed(
        out,
        dates=np.array([d.isoformat() for d in dates]),
        act_extent=np.array(act_extent),
        clim_med=np.array(clim_med),
        clim_lo=np.array(clim_lo),
        clim_hi=np.array(clim_hi),
        edge_med=np.packbits(edge_med, axis=None),
        edge_shape=np.array(edge_med.shape),
        x=x, y=y,
    )
    imin = int(np.nanargmin(act_extent))
    print(f"\nsaved {out}")
    print(f"2023 minimum in window: {act_extent[imin]:.2f} x10^6 km^2 on {dates[imin]}")
    print(f"  climatological median that day: {clim_med[imin]:.2f} x10^6 km^2")

if __name__ == "__main__":
    main()
