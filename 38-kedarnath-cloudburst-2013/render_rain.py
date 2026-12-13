#!/usr/bin/env python3
"""Render GPM IMERG daily rainfall over Uttarakhand, Northern Himalaya (Kedarnath),
styled after the NASA GRACE India frames (render_india.py) but for precipitation.

June 2013 — the early-monsoon month when a cloudburst over the upper Mandakini
valley triggered the Kedarnath flash floods, one of India's deadliest disasters.

Usage:
  render_rain.py frame 20130616 out.png     # single day
  render_rain.py frames                      # write all interpolated PNG frames to frames/
"""
import sys, os, glob, re, datetime
import numpy as np
import xarray as xr
import geopandas as gpd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Rectangle, FancyBboxPatch
from shapely.geometry import box as shp_box

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FRAMES = os.path.join(HERE, "frames")
SOI = "/Users/priyankashukla/Documents/miscellaneous/India/91/STATE_BOUNDARY.shp"

# ---- geographic view (lon_min, lon_max, lat_min, lat_max) ----
VIEW = [77.3, 81.3, 28.5, 31.6]     # display window (Uttarakhand + Himalayan front)
CROP = [76.3, 82.3, 27.5, 32.6]     # data crop window (a little wider than view)
CLAT = 30.0                          # latitude for aspect correction

# ---- Kedarnath (upper Mandakini valley, site of the 2013 cloudburst) ----
MAWS = (79.0669, 30.7352)            # Kedarnath (kept name MAWS for marker/accum reuse)
SOHRA = (78.0322, 30.3165)           # Dehradun (nearby context)

# ---- precipitation palette (mm/day): light blue -> green -> yellow -> red -> magenta ----
BOUNDS = [1, 2, 5, 10, 20, 35, 50, 75, 100, 150, 200, 300, 500]
COLORS = ["#d9f0ff", "#a6d8f5", "#6fb8e8", "#3f8fd6", "#2a5fc0", "#3fb56b",
          "#9bd24f", "#f6e55a", "#f6a93b", "#ef5f2b", "#d61f2b", "#8f1670"]
OVER = "#4a0a52"
OCEAN = "#101826"; LAND = "#1c2733"; PANEL = "#283747"
GRIDLW = 0.0


def load_boundaries():
    states = gpd.read_file(SOI).to_crs(4326)
    clip = shp_box(CROP[0], CROP[2], CROP[1], CROP[3])
    states = states[states.intersects(clip)].copy()
    states["geometry"] = states.intersection(clip)
    country = states.geometry.union_all() if hasattr(states.geometry, "union_all") \
        else states.geometry.unary_union
    return states, country


def neighbor_coasts():
    """Optional faint context coastline from Natural Earth (non-India). Best-effort."""
    try:
        import cartopy.io.shapereader as shpreader
        fn = shpreader.natural_earth(resolution="10m", category="physical", name="coastline")
        g = gpd.read_file(fn)
        clip = shp_box(CROP[0], CROP[2], CROP[1], CROP[3])
        g = g[g.intersects(clip)].copy()
        g["geometry"] = g.intersection(clip)
        g = g[~g.geometry.is_empty & g.geometry.notna()]
        if g.empty:
            return None          # landlocked region (e.g. Uttarakhand): no coastline
        return g
    except Exception:
        return None


def read_day(date_str):
    f = os.path.join(DATA, f"3B-DAY.MS.MRG.3IMERG.{date_str}-S000000-E235959.V07B.nc4")
    ds = xr.open_dataset(f, engine="netcdf4")
    p = ds["precipitation"].isel(time=0)          # dims (lon, lat), mm/day
    p = p.sel(lon=slice(CROP[0], CROP[1]), lat=slice(CROP[2], CROP[3]))
    lon = p.lon.values; lat = p.lat.values
    arr = p.values.T                               # -> (lat, lon)
    ds.close()
    return arr, lon, lat


def build_fig(states, country, coasts, lon, lat):
    cmap = ListedColormap(COLORS); cmap.set_over(OVER); cmap.set_bad(alpha=0)
    norm = BoundaryNorm(BOUNDS, cmap.N)
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100); fig.patch.set_facecolor(OCEAN)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_facecolor(OCEAN)
    ax.set_xlim(VIEW[0], VIEW[1]); ax.set_ylim(VIEW[2], VIEW[3])
    ax.set_aspect(1 / np.cos(np.deg2rad(CLAT))); ax.axis("off")

    # subtle land fill (India states) for context under the rain
    states.plot(ax=ax, facecolor=LAND, edgecolor="none", zorder=1)

    # precipitation layer (cell edges at midpoints)
    dx = np.diff(lon).mean(); dy = np.diff(lat).mean()
    xe = np.concatenate([lon - dx/2, [lon[-1] + dx/2]])
    ye = np.concatenate([lat - dy/2, [lat[-1] + dy/2]])
    X, Y = np.meshgrid(xe, ye)
    im = ax.pcolormesh(X, Y, np.ma.masked_all((len(lat), len(lon))),
                       cmap=cmap, norm=norm, shading="flat", zorder=2)

    # neighbour coastlines (faint) + India boundaries (bright)
    if coasts is not None:
        coasts.plot(ax=ax, color="#5a6b7a", linewidth=0.5, zorder=3)
    states.boundary.plot(ax=ax, color="#9fb1c2", linewidth=0.5, zorder=3.5)
    gpd.GeoSeries([country]).boundary.plot(ax=ax, color="white", linewidth=1.4, zorder=4)

    # ---- publication-style graticule: full grid over the map + neatline + ticks all sides ----
    from matplotlib.patches import Rectangle as _Rect
    lon_ticks = list(range(int(np.ceil(VIEW[0])), int(np.floor(VIEW[1])) + 1))
    lat_ticks = list(range(int(np.ceil(VIEW[2])), int(np.floor(VIEW[3])) + 1))
    gcol, glw, ga = "white", 0.6, 0.28
    for lo in lon_ticks:
        ax.plot([lo, lo], [VIEW[2], VIEW[3]], color=gcol, lw=glw, alpha=ga,
                dashes=(4, 3), zorder=3.2)
    for la in lat_ticks:
        ax.plot([VIEW[0], VIEW[1]], [la, la], color=gcol, lw=glw, alpha=ga,
                dashes=(4, 3), zorder=3.2)
    # tick marks on all four sides
    tx = (VIEW[3] - VIEW[2]) * 0.012      # vertical tick length (deg) at top/bottom
    ty = (VIEW[1] - VIEW[0]) * 0.012      # horizontal tick length (deg) at left/right
    for lo in lon_ticks:
        ax.plot([lo, lo], [VIEW[2], VIEW[2] + tx], color="white", lw=1.2, zorder=5.3)
        ax.plot([lo, lo], [VIEW[3] - tx, VIEW[3]], color="white", lw=1.2, zorder=5.3)
    for la in lat_ticks:
        ax.plot([VIEW[0], VIEW[0] + ty], [la, la], color="white", lw=1.2, zorder=5.3)
        ax.plot([VIEW[1] - ty, VIEW[1]], [la, la], color="white", lw=1.2, zorder=5.3)
    # degree labels (left + bottom, publication convention)
    for lo in lon_ticks:
        ax.text(lo, VIEW[2] + tx + 0.05, f"{lo}°E", ha="center", va="bottom",
                color="white", fontsize=11, zorder=6, path_effects=_stroke())
    for la in lat_ticks:
        ax.text(VIEW[0] + ty + 0.05, la, f"{la}°N", ha="left", va="center",
                color="white", fontsize=11, zorder=6, path_effects=_stroke())
    # neatline border framing the whole map
    ax.add_patch(_Rect((VIEW[0], VIEW[2]), VIEW[1] - VIEW[0], VIEW[3] - VIEW[2],
                       fill=False, edgecolor="white", linewidth=1.8, zorder=5.2))

    # Kedarnath marker + label
    for (lx, ly), name, dyl in [(MAWS, "Kedarnath", 0.09)]:
        ax.plot(lx, ly, marker="o", ms=9, mfc="none", mec="white", mew=2.0, zorder=7)
        ax.plot(lx, ly, marker="o", ms=3, color="white", zorder=7)
        ax.annotate(name, (lx, ly), xytext=(lx + 0.18, ly + dyl),
                    color="white", fontsize=15, fontweight="bold", zorder=7,
                    path_effects=_stroke())
        ax.text(lx + 0.18, ly + dyl - 0.16, f"{ly:.2f}°N, {lx:.2f}°E",
                color="#c3f6fe", fontsize=11, fontweight="bold", zorder=7,
                va="top", path_effects=_stroke())

    # dark banners behind header + credit for legibility over the rain field
    _banner(ax, 0.0, 0.885, 1.0, 0.115)          # top header band
    # titles (full names; acronym in parentheses once)
    ax.text(0.5, 0.975, "Global Precipitation Measurement (GPM)",
            transform=ax.transAxes, ha="center", va="top", color="white",
            fontsize=18, fontweight="bold", zorder=6, path_effects=_stroke())
    ax.text(0.5, 0.935,
            "Integrated Multi-satellite Retrievals (IMERG)  ·  Daily Rainfall over Uttarakhand, Northern Himalaya",
            transform=ax.transAxes, ha="center", va="top", color="#e4ecf4",
            fontsize=13.5, zorder=6, path_effects=_stroke())
    ax.text(0.5, 0.902, "Kedarnath cloudburst & flash floods  ·  June 2013",
            transform=ax.transAxes, ha="center", va="top", color="#b9ccdf",
            fontsize=11.5, style="italic", zorder=6, path_effects=_stroke())

    date_text = ax.text(0.985, 0.862, "", transform=ax.transAxes, ha="right", va="top",
                        color="white", fontsize=22, fontweight="bold", zorder=6,
                        path_effects=_stroke())
    accum_text = ax.text(0.985, 0.822, "", transform=ax.transAxes, ha="right", va="top",
                         color="#c3f6fe", fontsize=13, zorder=6, path_effects=_stroke())

    # source credit, bottom-left (raised above the longitude-label row)
    _banner(ax, 0.0, 0.0, 0.42, 0.205)
    ax.text(0.015, 0.085,
            "Data: National Aeronautics and Space Administration (NASA) /\n"
            "Japan Aerospace Exploration Agency (JAXA) — Global Precipitation\n"
            "Measurement IMERG Final Run, Version 07\nBoundaries: Survey of India",
            transform=ax.transAxes, ha="left", va="bottom", color="#b9c6d4",
            fontsize=9.5, linespacing=1.3, zorder=6, path_effects=_stroke())

    # legend
    lx, ly, lw, lh = 0.80, 0.045, 0.185, 0.52
    ax.add_patch(FancyBboxPatch((lx, ly), lw, lh, transform=ax.transAxes,
        boxstyle="round,pad=0.008,rounding_size=0.015", facecolor=PANEL,
        edgecolor="none", alpha=0.92, zorder=5))
    ax.text(lx + 0.012, ly + lh - 0.028, "Rainfall rate",
            transform=ax.transAxes, color="white", fontsize=13.5,
            fontweight="bold", va="top", zorder=6)
    ax.text(lx + 0.012, ly + lh - 0.062, "millimetres per day",
            transform=ax.transAxes, color="#b9c6d4", fontsize=10, va="top", zorder=6)
    labels = [f"{BOUNDS[i]}–{BOUNDS[i+1]}" for i in range(len(COLORS))]
    labels[-1] = f"{BOUNDS[-2]}–{BOUNDS[-1]}"
    rows = list(zip(labels, COLORS)) + [(f"> {BOUNDS[-1]}", OVER)]
    rows = rows[::-1]
    top = ly + lh - 0.10; step = (top - ly - 0.02) / (len(rows) - 1); sw, sh = 0.03, step*0.62
    for i, (lab, col) in enumerate(rows):
        yy = top - i * step
        ax.add_patch(Rectangle((lx + 0.012, yy - sh/2), sw, sh, transform=ax.transAxes,
            facecolor=col, edgecolor="#1b2733", linewidth=0.4, zorder=6))
        ax.text(lx + 0.012 + sw + 0.01, yy, lab, transform=ax.transAxes,
                color="white", fontsize=10, va="center", zorder=6)
    return fig, ax, im, date_text, accum_text


def _stroke():
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=2.5, foreground="#0b1017")]


def _banner(ax, x, y, w, h, nseg=60, amax=0.62):
    """Vertical dark gradient band (fades to transparent at inner edge) for text legibility."""
    from matplotlib.patches import Rectangle
    top = (y + h >= 0.5)  # header band fades downward; credit band fades upward
    for i in range(nseg):
        f = i / (nseg - 1)
        a = amax * (f if top else (1 - f))
        yy = y + h * i / nseg
        ax.add_patch(Rectangle((x, yy), w, h / nseg, transform=ax.transAxes,
                               facecolor=OCEAN, edgecolor="none", alpha=a, zorder=5.3))


def all_days():
    fs = sorted(glob.glob(os.path.join(DATA, "3B-DAY*V07B.nc4")))
    return [re.search(r"3IMERG\.(\d{8})", f).group(1) for f in fs]


def render_frame(date_str, out):
    states, country = load_boundaries()
    coasts = neighbor_coasts()
    arr, lon, lat = read_day(date_str)
    fig, ax, im, date_text, accum_text = build_fig(states, country, coasts, lon, lat)
    im.set_array(np.ma.masked_where(arr < BOUNDS[0], arr).ravel())
    d = datetime.datetime.strptime(date_str, "%Y%m%d")
    date_text.set_text(d.strftime("%-d %B %Y"))
    fig.savefig(out, dpi=100, facecolor=OCEAN); print("wrote", out)


def render_frames(steps=8, fps=24, holdsec=1.2):
    os.makedirs(FRAMES, exist_ok=True)
    for old in glob.glob(os.path.join(FRAMES, "f_*.png")):
        os.remove(old)
    states, country = load_boundaries()
    coasts = neighbor_coasts()
    dates = all_days()
    arrs, lon, lat = [], None, None
    maws_series = []
    for ds in dates:
        a, lon, lat = read_day(ds)
        arrs.append(a)
    # Mawsynram cumulative accumulation (point, nearest cell)
    jlat = int(np.abs(lat - MAWS[1]).argmin()); ilon = int(np.abs(lon - MAWS[0]).argmin())
    fig, ax, im, date_text, accum_text = build_fig(states, country, coasts, lon, lat)
    canvas = fig.canvas
    n = 0; cum = 0.0
    d0 = datetime.datetime.strptime(dates[0], "%Y%m%d")
    for i in range(len(arrs) - 1):
        a0, a1 = arrs[i], arrs[i + 1]
        day_i = datetime.datetime.strptime(dates[i], "%Y%m%d")
        for s in range(steps):
            t = s / steps
            a = a0 * (1 - t) + a1 * t
            # accumulation grows by that day's point rainfall across the interpolation
            cur = cum + a0[jlat, ilon] * t
            im.set_array(np.ma.masked_where(a < BOUNDS[0], a).ravel())
            dd = day_i + datetime.timedelta(days=t)
            date_text.set_text(dd.strftime("%-d %B %Y"))
            accum_text.set_text(f"Kedarnath June total: {cur:,.0f} mm")
            canvas.draw()
            buf = np.asarray(canvas.buffer_rgba())
            plt.imsave(os.path.join(FRAMES, f"f_{n:04d}.png"), buf)
            n += 1
        cum += a0[jlat, ilon]
    # final day held
    cum += arrs[-1][jlat, ilon]
    im.set_array(np.ma.masked_where(arrs[-1] < BOUNDS[0], arrs[-1]).ravel())
    date_text.set_text(datetime.datetime.strptime(dates[-1], "%Y%m%d").strftime("%-d %B %Y"))
    accum_text.set_text(f"Kedarnath June total: {cum:,.0f} mm")
    canvas.draw(); buf = np.asarray(canvas.buffer_rgba())
    for _ in range(int(fps * holdsec)):
        plt.imsave(os.path.join(FRAMES, f"f_{n:04d}.png"), buf); n += 1
    print(f"wrote {n} frames to {FRAMES}  (Kedarnath June total {cum:,.0f} mm)")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "frame":
        render_frame(sys.argv[2], sys.argv[3])
    elif mode == "frames":
        render_frames()
