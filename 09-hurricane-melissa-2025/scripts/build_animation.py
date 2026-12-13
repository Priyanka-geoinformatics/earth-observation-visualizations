"""Recreate a NASA-SVS-style animation of Hurricane Melissa (Oct 2025):
GPM IMERG rainfall over a dark Caribbean basemap, with a progressive storm
track (category labels) and a UTC time ticker.

Run with:
  python -I scripts/build_animation.py --test     # one frame -> frames/_test.png
  python -I scripts/build_animation.py             # all frames -> frames/, then mp4
Reads downloaded IMERG HDF5, so always invoke with -I.
"""
import os, sys, glob, csv, datetime as dt
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
import matplotlib.patheffects as pe
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# ----------------------------------------------------------------- config
EXTENT = [-86, -71, 12, 22]          # lon0, lon1, lat0, lat1 (Jamaica-centred)
BOX = dict(lon=(-88, -69), lat=(10, 24))   # IMERG read box (a bit wider)
IMERG_DIR = "data/imerg"
TRACK_CSV = "data/track/melissa_track.csv"
FRAME_DIR = "frames"
OUT_MP4 = "output/melissa_imerg.mp4"
FPS = 14
DPI = 100
FIGSIZE = (19.2, 10.8)               # 1920x1080

# IMERG-style rainfall colormap (mm/hr) with translucent low end
_LEVELS = [0.2, 0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50]
_COLORS = [
    "#3b4cc0", "#4a7fd4", "#49b7c9", "#49c96d", "#8ed94a",
    "#d7e34a", "#f2c13c", "#f2902c", "#e85a1f", "#d62f2f",
    "#b11b5a",
]
CMAP = LinearSegmentedColormap.from_list("imerg", _COLORS, N=256)
CMAP.set_under((0, 0, 0, 0))         # below lowest level -> transparent
NORM = BoundaryNorm(_LEVELS, ncolors=256, extend="max")

OCEAN = "#07121f"
LAND = "#242a2e"
COAST = "#6b7680"
FG = "#e8edf2"


def load_track():
    rows = []
    with open(TRACK_CSV) as f:
        for r in csv.DictReader(f):
            rows.append(r)
    times = np.array([dt.datetime.strptime(r["time_utc"], "%Y-%m-%dT%H:%M")
                      for r in rows])
    lat = np.array([float(r["lat"]) for r in rows])
    lon = np.array([float(r["lon"]) for r in rows])
    vmax = np.array([float(r["vmax_kt"]) for r in rows])
    labels = [r["label"] for r in rows]
    # category-change points (where the display label changes)
    changes = []
    prev = None
    for i, lab in enumerate(labels):
        if lab != prev:
            changes.append(i)
            prev = lab
    return times, lat, lon, vmax, labels, changes


def epoch(times):
    base = np.datetime64("2025-10-01T00:00")
    return np.array([(np.datetime64(t) - base) / np.timedelta64(1, "s")
                     for t in times])


def granule_time(path):
    # ...3IMERG.20251028-S013000-E015959.0090.V07B.HDF5
    b = os.path.basename(path)
    datepart = b.split(".3IMERG.")[1][:8]
    spart = b.split("-S")[1][:6]
    return dt.datetime.strptime(datepart + spart, "%Y%m%d%H%M%S")


def read_precip(path, ilon, ilat):
    try:
        with h5py.File(path, "r") as h:
            p = h["Grid"]["precipitation"][0]      # (lon, lat)
        sub = p[ilon[0]:ilon[-1] + 1, ilat[0]:ilat[-1] + 1]
        sub = np.where(sub < 0, np.nan, sub)       # fill -> nan
        return sub.T                                # (lat, lon)
    except (OSError, KeyError):
        return None                                 # truncated/partial file


def build_axes():
    fig = plt.figure(figsize=FIGSIZE, dpi=DPI)
    fig.patch.set_facecolor("black")
    ax = plt.axes([0, 0, 1, 1], projection=ccrs.PlateCarree())
    ax.set_extent(EXTENT, crs=ccrs.PlateCarree())
    ax.set_facecolor(OCEAN)
    ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor=LAND, zorder=1)
    ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor=OCEAN, zorder=0)
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"),
                   edgecolor=COAST, linewidth=0.6, zorder=3)
    ax.add_feature(cfeature.BORDERS.with_scale("10m"),
                   edgecolor=COAST, linewidth=0.3, alpha=0.6, zorder=3)
    # Jamaica label
    ax.text(-77.3, 18.1, "JAMAICA", color=FG, fontsize=11, weight="bold",
            ha="center", va="center", zorder=6, alpha=0.85,
            transform=ccrs.PlateCarree(),
            path_effects=[pe.withStroke(linewidth=2.5, foreground="black")])
    return fig, ax


def main():
    test = "--test" in sys.argv
    os.makedirs(FRAME_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(OUT_MP4), exist_ok=True)

    files = sorted(glob.glob(f"{IMERG_DIR}/*.HDF5"))
    if not files:
        print("no IMERG files yet"); return
    # index grid from first file
    with h5py.File(files[0], "r") as h:
        lon = h["Grid"]["lon"][:]; lat = h["Grid"]["lat"][:]
    ilon = np.where((lon >= BOX["lon"][0]) & (lon <= BOX["lon"][1]))[0]
    ilat = np.where((lat >= BOX["lat"][0]) & (lat <= BOX["lat"][1]))[0]
    sub_lon = lon[ilon]; sub_lat = lat[ilat]

    times, tlat, tlon, tvmax, labels, changes = load_track()
    tepoch = epoch(times)

    fig, ax = build_axes()
    # static precip mesh (updated per frame)
    mesh = ax.pcolormesh(sub_lon, sub_lat, np.full((sub_lat.size, sub_lon.size), np.nan),
                         cmap=CMAP, norm=NORM, shading="gouraud", zorder=2,
                         transform=ccrs.PlateCarree())
    # colorbar
    cax = fig.add_axes([0.72, 0.08, 0.22, 0.022])
    cb = fig.colorbar(mesh, cax=cax, orientation="horizontal",
                      ticks=[0.5, 2, 5, 10, 20, 50])
    cb.set_label("Rainfall rate (millimetres per hour)", color=FG, fontsize=11)
    cb.ax.xaxis.set_tick_params(color=FG, labelcolor=FG)
    cb.outline.set_edgecolor(FG)

    # dynamic artists
    (trackline,) = ax.plot([], [], color="white", lw=1.6, alpha=0.9, zorder=4,
                           transform=ccrs.PlateCarree())
    (dot,) = ax.plot([], [], marker="o", color="white", markersize=9,
                     markeredgecolor="black", zorder=5,
                     transform=ccrs.PlateCarree())
    intlabel = ax.text(0, 0, "", color=FG, fontsize=12, weight="bold",
                       ha="left", va="bottom", zorder=7,
                       transform=ccrs.PlateCarree(),
                       path_effects=[pe.withStroke(linewidth=2.5, foreground="black")])
    catlabels = []  # created lazily

    # titles / credits (static)
    ax.text(0.015, 0.95, "Hurricane Melissa", transform=ax.transAxes,
            color=FG, fontsize=26, weight="bold", zorder=7,
            path_effects=[pe.withStroke(linewidth=3, foreground="black")])
    ax.text(0.015, 0.915, "NASA Global Precipitation Measurement (IMERG) rainfall",
            transform=ax.transAxes, color=FG, fontsize=13, zorder=7,
            path_effects=[pe.withStroke(linewidth=2.5, foreground="black")])
    ax.text(0.015, 0.03,
            "Precipitation: NASA GPM IMERG (Late Run)   |   "
            "Storm track: NOAA National Hurricane Center best track",
            transform=ax.transAxes, color=FG, fontsize=10, alpha=0.8, zorder=7,
            path_effects=[pe.withStroke(linewidth=2, foreground="black")])
    ticker = ax.text(0.015, 0.075, "", transform=ax.transAxes, color=FG,
                     fontsize=18, weight="bold", family="monospace", zorder=7,
                     path_effects=[pe.withStroke(linewidth=2.5, foreground="black")])

    base = np.datetime64("2025-10-01T00:00")

    def frame_times():
        return [granule_time(f) for f in files]

    gtimes = frame_times()

    def render(i):
        ft = gtimes[i]
        sub = read_precip(files[i], ilon, ilat)
        if sub is None:
            return False
        mesh.set_array(sub.ravel())
        # interpolate position
        te = (np.datetime64(ft) - base) / np.timedelta64(1, "s")
        clon = np.interp(te, tepoch, tlon)
        clat = np.interp(te, tepoch, tlat)
        # progressive path: synoptic points up to now + current interp point
        mask = times <= ft
        pxs = list(tlon[mask]) + [clon]
        pys = list(tlat[mask]) + [clat]
        trackline.set_data(pxs, pys)
        dot.set_data([clon], [clat])
        # category-change labels up to now
        for art in catlabels:
            art.remove()
        catlabels.clear()
        for idx in changes:
            if times[idx] <= ft and EXTENT[0] + 0.3 < tlon[idx] < EXTENT[1] - 0.3 \
                    and EXTENT[2] + 0.3 < tlat[idx] < EXTENT[3] - 0.3:
                catlabels.append(ax.text(
                    tlon[idx] + 0.15, tlat[idx] + 0.15, labels[idx],
                    color="white", fontsize=12, weight="bold", zorder=6,
                    transform=ccrs.PlateCarree(),
                    path_effects=[pe.withStroke(linewidth=2.5, foreground="black")]))
        # moving intensity readout near the eye
        cv = float(np.interp(te, tepoch, tvmax))
        if cv < 34:
            word = "Tropical Depression"
        elif cv < 64:
            word = "Tropical Storm"
        else:
            n = "5" if cv >= 137 else "4" if cv >= 113 else "3" if cv >= 96 \
                else "2" if cv >= 83 else "1"
            word = f"Category {n}"
        intlabel.set_position((clon + 0.35, clat + 0.35))
        intlabel.set_text(f"{word}  ·  {cv * 1.15078:.0f} mph")
        ticker.set_text(ft.strftime("%d %b %Y  %H:%M UTC"))

    if test:
        # nearest readable frame to landfall
        target = dt.datetime(2025, 10, 28, 12, 0)
        order = sorted(range(len(gtimes)), key=lambda k: abs(gtimes[k] - target))
        i = order[0]
        for k in order:
            if render(k) is not False:
                i = k
                break
        out = f"{FRAME_DIR}/_test.png"
        fig.savefig(out, dpi=DPI, facecolor="black")
        print(f"wrote {out} for {gtimes[i]}  ({len(files)} granules present)")
        return

    j = 0
    for i in range(len(files)):
        if render(i) is False:
            print(f"skip partial/bad granule {i}: {os.path.basename(files[i])}")
            continue
        fig.savefig(f"{FRAME_DIR}/f{j:04d}.png", dpi=DPI, facecolor="black")
        if j % 20 == 0:
            print(f"frame {j+1} (granule {i+1}/{len(files)})  {gtimes[i]}")
        j += 1
    print(f"rendered {j} frames from {len(files)} granules")


if __name__ == "__main__":
    main()
