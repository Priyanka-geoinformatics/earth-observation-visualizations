#!/usr/bin/env python
"""Render the polished NISAR false-color composite figure from cached arrays.

Reads data/tile_s1.npz (built by build_composite.py) and produces a labeled
publication PNG in figures/. Re-runnable for tuning (no network).
"""
import os, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrow
import cartopy.crs as ccrs
import cartopy.io.shapereader as shpreader
from pyproj import Transformer

HERE = os.path.dirname(__file__)
DATA = os.path.join(HERE, "..", "data", "tile_s1.npz")
FIG  = os.path.join(HERE, "..", "figures", "nisar_punjab_rice_falsecolor.png")
SOI_STATE = os.path.join(HERE, "..", "..", "India", "91", "STATE_BOUNDARY.shp")

# per-channel contrast stretch (percentiles) + gamma
CH = dict(R=(5, 97), G=(5, 98), B=(8, 97))
GAMMA = 0.85

# Survey of India Lambert Conformal Conic (from STATE_BOUNDARY.prj)
SOI_CRS = ccrs.LambertConformal(
    central_longitude=80.0, central_latitude=24.0,
    false_easting=4_000_000, false_northing=4_000_000,
    standard_parallels=(12.472944, 35.172806),
    globe=ccrs.Globe(ellipse="WGS84"))


def stretch(a, lo, hi):
    v = a[np.isfinite(a)]
    p0, p1 = np.nanpercentile(v, [lo, hi])
    out = np.clip((a - p0) / (p1 - p0 + 1e-9), 0, 1)
    return np.where(np.isfinite(a), out, 0.0) ** GAMMA


def main():
    d = np.load(DATA, allow_pickle=True)
    hh, hv, chg = d["hh_mean"], d["hv_mean"], d["hv_chg"]
    ext_m = d["extent"]; epsg = int(d["epsg"])
    dates = [str(x) for x in d["dates"]]
    R = stretch(hh, *CH["R"]); G = stretch(hv, *CH["G"]); B = stretch(chg, *CH["B"])
    rgb = np.dstack([R, G, B])

    # UTM extent -> lon/lat for tick labels & inset marker
    tr = Transformer.from_crs(epsg, 4326, always_xy=True)
    L, Rt, Bt, T = ext_m
    lon0, lat0 = tr.transform(L, Bt); lon1, lat1 = tr.transform(Rt, T)
    clon, clat = tr.transform((L + Rt) / 2, (Bt + T) / 2)

    fig = plt.figure(figsize=(11, 11.4), facecolor="white")
    ax = fig.add_axes([0.07, 0.195, 0.86, 0.665])
    ax.imshow(rgb, extent=[L, Rt, Bt, T], origin="upper", interpolation="nearest")
    ax.set_xlim(L, Rt); ax.set_ylim(Bt, T)

    # lon/lat tick labels along the UTM axes
    xt = np.linspace(L, Rt, 5); yt = np.linspace(Bt, T, 5)
    ax.set_xticks(xt); ax.set_yticks(yt)
    ax.set_xticklabels([f"{tr.transform(xx, Bt)[0]:.2f}°E" for xx in xt], fontsize=9)
    ax.set_yticklabels([f"{tr.transform(L, yy)[1]:.2f}°N" for yy in yt],
                       fontsize=9, rotation=90, va="center")
    ax.tick_params(length=3, color="0.4")
    for s in ax.spines.values():
        s.set_color("0.4")

    # scale bar (2 km)
    barlen = 2000.0
    bx = L + (Rt - L) * 0.06; by = Bt + (T - Bt) * 0.06
    ax.add_patch(Rectangle((bx, by), barlen, (T - Bt) * 0.006,
                           color="white", ec="black", lw=0.6, zorder=5))
    ax.text(bx + barlen / 2, by + (T - Bt) * 0.022, "2 km", color="white",
            ha="center", va="bottom", fontsize=9, fontweight="bold",
            path_effects=_oe(), zorder=6)
    # north arrow
    nx = Rt - (Rt - L) * 0.05; ny = Bt + (T - Bt) * 0.07
    ax.annotate("N", xy=(nx, ny + (T - Bt) * 0.06), xytext=(nx, ny),
                ha="center", va="center", color="white", fontsize=12,
                fontweight="bold", path_effects=_oe(), zorder=6,
                arrowprops=dict(arrowstyle="-|>", color="white", lw=2))

    # titles
    fig.text(0.08, 0.955, "A season of rice, seen through cloud by radar",
             fontsize=19, fontweight="bold", color="#15223b")
    fig.text(0.08, 0.918,
             "NASA–ISRO Synthetic Aperture Radar (NISAR) L-band composite  ·  "
             "Faridkot–Moga rice belt, Punjab, India", fontsize=12, color="#3a4a66")
    fig.text(0.08, 0.895,
             "Four acquisitions, 9 Oct – 14 Nov 2026, over the kharif rice "
             "harvest  ·  10 m geocoded pixels", fontsize=10.5, color="#55617a")

    # RGB legend
    leg = [("#19c219", "Green — standing vegetation",
            "cross-polarized (HV) radar return from crop canopy"),
           ("#e23b2e", "Red — bare / unvegetated ground",
            "co-polarized (HH) surface return from harvested & open fields"),
           ("#3a6bff", "Blue — rapid change through the season",
            "how much the vegetation return varied between the four dates")]
    y = 0.145
    for col, head, sub in leg:
        fig.patches.append(plt.Rectangle((0.07, y - 0.004), 0.019, 0.019,
                           transform=fig.transFigure, color=col, ec="0.3", lw=0.5))
        fig.text(0.098, y + 0.010, head, fontsize=10.5, fontweight="bold",
                 color="#15223b", va="center")
        fig.text(0.098, y - 0.006, sub, fontsize=8.6, color="#55617a", va="center")
        y -= 0.040

    fig.text(0.93, 0.018,
             "Data: NISAR L2 GCOV (ASF DAAC / NASA Earthdata), descending "
             "track 135 frame 073  ·  Boundary: Survey of India",
             fontsize=7.6, color="#8a93a6", ha="right")

    # locator inset: India with Punjab highlighted (Survey of India boundary)
    iax = fig.add_axes([0.70, 0.60, 0.235, 0.26], projection=SOI_CRS)
    iax.set_extent([68, 98, 7, 37], crs=ccrs.PlateCarree())
    for rec in shpreader.Reader(SOI_STATE).records():
        st = str(rec.attributes.get("STATE", "")).upper()
        is_pb = "PUNJAB" in st
        iax.add_geometries([rec.geometry], crs=SOI_CRS,
                           facecolor="#e23b2e" if is_pb else "#eef1f6",
                           edgecolor="#9aa3b4", linewidth=0.3, zorder=2)
    iax.plot(clon, clat, marker="o", ms=6, mfc="#1b2a4a", mec="white",
             mew=1.0, transform=ccrs.PlateCarree(), zorder=5)
    iax.set_facecolor("white")
    iax.text(0.5, -0.06, "Tile in Punjab, India", transform=iax.transAxes,
             ha="center", va="top", fontsize=8.2, color="#3a4a66",
             bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    for s in iax.spines.values():
        s.set_edgecolor("0.6")

    fig.savefig(FIG, dpi=200, facecolor="white")
    print("saved ->", os.path.abspath(FIG))
    print("tile lon %.3f..%.3f  lat %.3f..%.3f" % (lon0, lon1, lat0, lat1))


def _oe():
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=2.2, foreground="black")]


if __name__ == "__main__":
    main()
