#!/usr/bin/env python3
"""Render India JJAS 2023 cumulative rainfall-anomaly frames / animation.

Diverging brown->green scale: browns/reds = deficit, greens/blues = surplus.
Data: data/anomaly_india.npz (built by build_anomaly.py). Boundaries: Survey of India.

Usage:
  render_anomaly.py frame 60 out.png     # single day index (0 = 1 Jun)
  render_anomaly.py frames               # all interpolated PNG frames -> frames/
"""
import sys, os, glob, datetime
import numpy as np
import geopandas as gpd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import PathPatch, Rectangle, FancyBboxPatch
from matplotlib.path import Path
from shapely.ops import unary_union

HERE = os.path.dirname(os.path.abspath(__file__))
NPZ = os.path.join(HERE, "data", "anomaly_india.npz")
FRAMES = os.path.join(HERE, "frames")
SOI = "/Users/priyankashukla/Documents/miscellaneous/India/91/STATE_BOUNDARY.shp"

VIEW = [67.0, 98.5, 6.0, 37.8]
CLAT = 22.0

# diverging anomaly palette (mm): deficit (brown/red) <-> surplus (green)
BOUNDS = [-400, -250, -150, -100, -60, -30, -10, 10, 30, 60, 100, 150, 250, 400]
COLORS = ["#4a2500", "#7f3b06", "#b35a1a", "#cf8c3f", "#e3b872", "#f2e0a8",
          "#eef0ee", "#c7e6d8", "#8fcfb6", "#4fae8c", "#2b8f6b", "#146b50", "#06402e"]
UNDER = "#2a1400"; OVER = "#02261a"
OCEAN = "#0e1620"; LAND = "#1b2531"; PANEL = "#283747"
LEGEND = [("+400 and above", "#02261a"), ("+250 to +400", "#06402e"),
          ("+150 to +250", "#146b50"), ("+100 to +150", "#2b8f6b"),
          ("+60 to +100", "#4fae8c"), ("+30 to +60", "#8fcfb6"),
          ("+10 to +30", "#c7e6d8"), ("-10 to +10 (near normal)", "#eef0ee"),
          ("-30 to -10", "#f2e0a8"), ("-60 to -30", "#e3b872"),
          ("-100 to -60", "#cf8c3f"), ("-150 to -100", "#b35a1a"),
          ("-250 to -150", "#7f3b06"), ("-400 to -250", "#4a2500"),
          ("-400 and below", "#2a1400")]


def _stroke():
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=2.5, foreground="#070b11")]


def _banner(ax, x, y, w, h, nseg=60, amax=0.62):
    top = (y + h >= 0.5)
    for i in range(nseg):
        f = i / (nseg - 1)
        a = amax * (f if top else (1 - f))
        ax.add_patch(Rectangle((x, y + h * i / nseg), w, h / nseg, transform=ax.transAxes,
                               facecolor=OCEAN, edgecolor="none", alpha=a, zorder=5.3))


def geom_path(geom):
    polys = geom.geoms if geom.geom_type == "MultiPolygon" else [geom]
    v, c = [], []
    for p in polys:
        for r in [p.exterior, *p.interiors]:
            xy = np.asarray(r.coords)
            if len(xy) < 3:
                continue
            v.extend(xy); c.append(Path.MOVETO)
            c.extend([Path.LINETO] * (len(xy) - 2)); c.append(Path.CLOSEPOLY)
    return Path(v, c)


def load_boundaries():
    states = gpd.read_file(SOI).to_crs(4326)
    country = unary_union(states.geometry.values)
    return states, country


def india_mask(lon, lat, country):
    """Boolean (lat,lon) mask of cells whose centre lies inside India."""
    from shapely.geometry import Point
    from shapely.prepared import prep
    pc = prep(country)
    LON, LAT = np.meshgrid(lon, lat)
    flat = np.array([pc.contains(Point(x, y)) for x, y in zip(LON.ravel(), LAT.ravel())])
    return flat.reshape(LON.shape)


def build_fig(states, country, lon, lat):
    cmap = ListedColormap(COLORS); cmap.set_under(UNDER); cmap.set_over(OVER); cmap.set_bad(alpha=0)
    norm = BoundaryNorm(BOUNDS, cmap.N)
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100); fig.patch.set_facecolor(OCEAN)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_facecolor(OCEAN)
    ax.set_xlim(VIEW[0], VIEW[1]); ax.set_ylim(VIEW[2], VIEW[3])
    ax.set_aspect(1 / np.cos(np.deg2rad(CLAT))); ax.axis("off")

    cpath = geom_path(country)
    clip = PathPatch(cpath, transform=ax.transData, facecolor=LAND, edgecolor="none", zorder=1)
    ax.add_patch(clip)
    dx = np.diff(lon).mean(); dy = np.diff(lat).mean()
    xe = np.concatenate([lon - dx / 2, [lon[-1] + dx / 2]])
    ye = np.concatenate([lat - dy / 2, [lat[-1] + dy / 2]])
    X, Y = np.meshgrid(xe, ye)
    im = ax.pcolormesh(X, Y, np.ma.masked_all((len(lat), len(lon))),
                       cmap=cmap, norm=norm, shading="flat", zorder=2)
    im.set_clip_path(clip)

    states.boundary.plot(ax=ax, color="#3b4350", linewidth=0.5, zorder=3)
    ax.add_patch(PathPatch(cpath, transform=ax.transData, facecolor="none",
                           edgecolor="white", linewidth=1.5, zorder=4))

    # graticule (publication style)
    lon_t = range(int(np.ceil(VIEW[0])) // 5 * 5, int(VIEW[1]) + 1, 5)
    lat_t = range(int(np.ceil(VIEW[2])) // 5 * 5, int(VIEW[3]) + 1, 5)
    for lo in lon_t:
        if lo < VIEW[0]:
            continue
        ax.plot([lo, lo], [VIEW[2], VIEW[3]], color="white", lw=0.5, alpha=0.18, dashes=(4, 3), zorder=3.1)
        ax.text(lo, VIEW[2] + 0.35, f"{lo}°E", ha="center", va="bottom",
                color="white", fontsize=10.5, zorder=6, path_effects=_stroke())
    for la in lat_t:
        if la < VIEW[2]:
            continue
        ax.plot([VIEW[0], VIEW[1]], [la, la], color="white", lw=0.5, alpha=0.18, dashes=(4, 3), zorder=3.1)
        ax.text(VIEW[0] + 0.3, la, f"{la}°N", ha="left", va="center",
                color="white", fontsize=10.5, zorder=6, path_effects=_stroke())

    # header
    _banner(ax, 0.0, 0.885, 1.0, 0.115)
    ax.text(0.5, 0.975, "Global Precipitation Measurement (GPM)",
            transform=ax.transAxes, ha="center", va="top", color="white",
            fontsize=18, fontweight="bold", zorder=6, path_effects=_stroke())
    ax.text(0.5, 0.935,
            "Integrated Multi-satellite Retrievals (IMERG)  ·  Monsoon Rainfall Anomaly over India",
            transform=ax.transAxes, ha="center", va="top", color="#e4ecf4",
            fontsize=13.5, zorder=6, path_effects=_stroke())
    ax.text(0.5, 0.902,
            "2023 El Nino monsoon  ·  cumulative departure from the 2001-2020 average (June-September)",
            transform=ax.transAxes, ha="center", va="top", color="#b9ccdf",
            fontsize=11.5, style="italic", zorder=6, path_effects=_stroke())

    date_text = ax.text(0.985, 0.862, "", transform=ax.transAxes, ha="right", va="top",
                        color="white", fontsize=22, fontweight="bold", zorder=6, path_effects=_stroke())
    accum_text = ax.text(0.985, 0.822, "", transform=ax.transAxes, ha="right", va="top",
                         color="#f2e0a8", fontsize=13, zorder=6, path_effects=_stroke())

    # credit
    _banner(ax, 0.0, 0.0, 0.42, 0.175)
    ax.text(0.015, 0.06,
            "Data: National Aeronautics and Space Administration (NASA) /\n"
            "Japan Aerospace Exploration Agency (JAXA) — Global Precipitation\n"
            "Measurement IMERG V07 (daily 2023 vs 2001-2020 monthly climatology)\n"
            "Boundaries: Survey of India",
            transform=ax.transAxes, ha="left", va="bottom", color="#b9c6d4",
            fontsize=9.5, linespacing=1.3, zorder=6, path_effects=_stroke())

    # legend
    lx, ly, lw, lh = 0.805, 0.03, 0.188, 0.63
    ax.add_patch(FancyBboxPatch((lx, ly), lw, lh, transform=ax.transAxes,
        boxstyle="round,pad=0.008,rounding_size=0.015", facecolor=PANEL, edgecolor="none", alpha=0.92, zorder=5))
    ax.text(lx + 0.012, ly + lh - 0.028, "Rainfall anomaly", transform=ax.transAxes,
            color="white", fontsize=13.5, fontweight="bold", va="top", zorder=6)
    ax.text(lx + 0.012, ly + lh - 0.058, "cumulative, millimetres", transform=ax.transAxes,
            color="#b9c6d4", fontsize=10, va="top", zorder=6)
    top = ly + lh - 0.095; step = (top - ly - 0.015) / (len(LEGEND) - 1); sw, sh = 0.028, step * 0.62
    for i, (lab, col) in enumerate(LEGEND):
        yy = top - i * step
        ax.add_patch(Rectangle((lx + 0.012, yy - sh / 2), sw, sh, transform=ax.transAxes,
            facecolor=col, edgecolor="#1b2733", linewidth=0.4, zorder=6))
        ax.text(lx + 0.012 + sw + 0.008, yy, lab, transform=ax.transAxes,
                color="white", fontsize=8.8, va="center", zorder=6)
    return fig, ax, im, date_text, accum_text


def load():
    d = np.load(NPZ, allow_pickle=True)
    return d


def render_frame(idx, out):
    d = load(); lon = d["lon"]; lat = d["lat"]
    states, country = load_boundaries()
    fig, ax, im, date_text, accum_text = build_fig(states, country, lon, lat)
    a = d["anomaly"][idx]
    im.set_array(a.ravel())
    msk = india_mask(lon, lat, country)
    dt = datetime.datetime.strptime(str(d["dates"][idx]), "%Y%m%d")
    date_text.set_text(dt.strftime("%-d %B %Y"))
    accum_text.set_text(f"All-India mean: {np.nanmean(a[msk]):+.0f} mm")
    fig.savefig(out, dpi=100, facecolor=OCEAN); print("wrote", out)


def render_frames(steps=3, fps=24, holdsec=1.5):
    os.makedirs(FRAMES, exist_ok=True)
    for old in glob.glob(os.path.join(FRAMES, "f_*.png")):
        os.remove(old)
    d = load(); lon = d["lon"]; lat = d["lat"]; dates = [str(x) for x in d["dates"]]
    anom = d["anomaly"]
    states, country = load_boundaries()
    msk = india_mask(lon, lat, country)
    fig, ax, im, date_text, accum_text = build_fig(states, country, lon, lat)
    canvas = fig.canvas; n = 0

    def push(a, dt):
        nonlocal n
        im.set_array(a.ravel())
        date_text.set_text(dt.strftime("%-d %B %Y"))
        accum_text.set_text(f"All-India mean: {np.nanmean(a[msk]):+.0f} mm")
        canvas.draw(); buf = np.asarray(canvas.buffer_rgba())
        plt.imsave(os.path.join(FRAMES, f"f_{n:04d}.png"), buf); n += 1

    for i in range(len(dates) - 1):
        a0, a1 = anom[i], anom[i + 1]
        d0 = datetime.datetime.strptime(dates[i], "%Y%m%d")
        for s in range(steps):
            t = s / steps
            push(a0 * (1 - t) + a1 * t, d0 + datetime.timedelta(days=t))
    last = datetime.datetime.strptime(dates[-1], "%Y%m%d")
    for _ in range(int(fps * holdsec)):
        push(anom[-1], last)
    print(f"wrote {n} frames; season-end All-India mean {np.nanmean(anom[-1][msk]):+.0f} mm")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "frame":
        render_frame(int(sys.argv[2]), sys.argv[3])
    elif mode == "frames":
        render_frames()
