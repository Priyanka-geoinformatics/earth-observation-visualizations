"""NASA-SVS-style GLOBE recreation of Hurricane Melissa (Oct 2025), matching
the 2017 hurricane-tracks video look: orthographic Earth, topographic basemap,
green->red GPM IMERG rainfall, white storm track with category numbers, and a
minimal date stamp. No title / colorbar / credits baked in (put those in the post).

  python -I scripts/build_globe.py --test   # one frame -> frames/_globe_test.png
  python -I scripts/build_globe.py           # all frames -> frames_globe/, then mp4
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

# ------------------------------------------------------------------ config
CENTER = (-74.0, 16.0)               # globe centre lon, lat (Caribbean)
HALFWIDTH = 5.9e6                     # projected half-width (m); >~5.5e6 shows the limb
EXTENT = [-110, -38, -8, 44]         # lon/lat box used only to cull off-globe labels
BOX = dict(lon=(-92, -60), lat=(6, 30))    # IMERG read box
IMERG_DIR = "data/imerg"
TRACK_CSV = "data/track/melissa_track.csv"
FRAME_DIR = "frames_globe"
OUT_MP4 = "output/melissa_globe.mp4"
FPS = 14
DPI = 100
FIGSIZE = (19.2, 10.8)

# green -> red rainfall palette (no blue), transparent low end  (mm/hr)
_LEVELS = [0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50]
_COLORS = [
    "#1a9c54", "#4fb848", "#8fd14a", "#c6e24a", "#f2e23a",
    "#f7b32e", "#f2821f", "#e8511c", "#d62f2f", "#9e1a2f",
]
CMAP = LinearSegmentedColormap.from_list("imerg_gr", _COLORS, N=256)
CMAP.set_under((0, 0, 0, 0))
NORM = BoundaryNorm(_LEVELS, ncolors=256, extend="max")

OCEAN = "#24435e"                     # slate ocean under relief gaps
FG = "#f2f2f2"


def load_track():
    rows = list(csv.DictReader(open(TRACK_CSV)))
    times = np.array([dt.datetime.strptime(r["time_utc"], "%Y-%m-%dT%H:%M") for r in rows])
    lat = np.array([float(r["lat"]) for r in rows])
    lon = np.array([float(r["lon"]) for r in rows])
    vmax = np.array([float(r["vmax_kt"]) for r in rows])
    labels = [r["label"] for r in rows]
    changes, prev = [], None
    for i, lab in enumerate(labels):
        if lab != prev:
            changes.append(i); prev = lab
    return times, lat, lon, vmax, labels, changes


def granule_time(path):
    b = os.path.basename(path)
    datepart = b.split(".3IMERG.")[1][:8]
    spart = b.split("-S")[1][:6]
    return dt.datetime.strptime(datepart + spart, "%Y%m%d%H%M%S")


def read_precip(path, ilon, ilat):
    try:
        with h5py.File(path, "r") as h:
            p = h["Grid"]["precipitation"][0]
        sub = p[ilon[0]:ilon[-1] + 1, ilat[0]:ilat[-1] + 1]
        return np.where(sub < 0, np.nan, sub).T
    except (OSError, KeyError):
        return None


def main():
    test = "--test" in sys.argv
    os.makedirs(FRAME_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(OUT_MP4), exist_ok=True)

    files = sorted(glob.glob(f"{IMERG_DIR}/*.HDF5"))
    if not files:
        print("no IMERG files"); return
    with h5py.File(files[0], "r") as h:
        lon = h["Grid"]["lon"][:]; lat = h["Grid"]["lat"][:]
    ilon = np.where((lon >= BOX["lon"][0]) & (lon <= BOX["lon"][1]))[0]
    ilat = np.where((lat >= BOX["lat"][0]) & (lat <= BOX["lat"][1]))[0]
    sub_lon, sub_lat = lon[ilon], lat[ilat]

    times, tlat, tlon, tvmax, labels, changes = load_track()
    base = np.datetime64("2025-10-01T00:00")
    tepoch = np.array([(np.datetime64(t) - base) / np.timedelta64(1, "s") for t in times])

    proj = ccrs.Orthographic(CENTER[0], CENTER[1])
    fig = plt.figure(figsize=FIGSIZE, dpi=DPI)
    fig.patch.set_facecolor("black")
    ax = plt.axes([0, 0, 1, 1], projection=proj)
    hw = HALFWIDTH
    hh = hw * FIGSIZE[1] / FIGSIZE[0]
    ax.set_xlim(-hw, hw)
    ax.set_ylim(-hh, hh)
    ax.set_facecolor("black")
    # topographic basemap (Natural Earth shaded relief) + ocean fill
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor=OCEAN, zorder=0)
    ax.stock_img()                                   # land/ocean relief
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"),
                   edgecolor="#9aa3ab", linewidth=0.4, zorder=3)

    mesh = ax.pcolormesh(sub_lon, sub_lat,
                         np.full((sub_lat.size, sub_lon.size), np.nan),
                         cmap=CMAP, norm=NORM, shading="gouraud", zorder=2,
                         transform=ccrs.PlateCarree())
    (trackline,) = ax.plot([], [], color="white", lw=1.8, alpha=0.95, zorder=4,
                           transform=ccrs.PlateCarree())
    (dot,) = ax.plot([], [], marker="o", color="white", markersize=8,
                     markeredgecolor="black", zorder=5, transform=ccrs.PlateCarree())
    catlabels = []
    ticker = fig.text(0.02, 0.05, "", color=FG, fontsize=20, family="monospace",
                      weight="bold",
                      path_effects=[pe.withStroke(linewidth=3, foreground="black")])

    gtimes = [granule_time(f) for f in files]

    def render(i):
        ft = gtimes[i]
        sub = read_precip(files[i], ilon, ilat)
        if sub is None:
            return False
        mesh.set_array(sub.ravel())
        te = (np.datetime64(ft) - base) / np.timedelta64(1, "s")
        clon = float(np.interp(te, tepoch, tlon)); clat = float(np.interp(te, tepoch, tlat))
        mask = times <= ft
        trackline.set_data(list(tlon[mask]) + [clon], list(tlat[mask]) + [clat])
        dot.set_data([clon], [clat])
        for art in catlabels:
            art.remove()
        catlabels.clear()
        for ci, idx in enumerate(changes):
            if times[idx] <= ft and EXTENT[0] + 2 < tlon[idx] < EXTENT[1] - 2 \
                    and EXTENT[2] + 2 < tlat[idx] < EXTENT[3] - 2:
                dx = 0.4 if ci % 2 == 0 else -1.0
                dy = 0.5 + (ci % 3) * 0.9
                catlabels.append(ax.text(
                    tlon[idx] + dx, tlat[idx] + dy, labels[idx], color="white",
                    fontsize=12, weight="bold", zorder=6, transform=ccrs.PlateCarree(),
                    path_effects=[pe.withStroke(linewidth=2.5, foreground="black")]))
        ticker.set_text(ft.strftime("%d %b %Y  %H:%M"))
        return True

    if test:
        target = dt.datetime(2025, 10, 28, 12, 0)
        order = sorted(range(len(gtimes)), key=lambda k: abs(gtimes[k] - target))
        i = order[0]
        for k in order:
            if render(k):
                i = k; break
        fig.savefig(f"{FRAME_DIR}/_globe_test.png", dpi=DPI, facecolor="black")
        print(f"wrote {FRAME_DIR}/_globe_test.png for {gtimes[i]}  ({len(files)} granules)")
        return

    j = 0
    for i in range(len(files)):
        if not render(i):
            continue
        fig.savefig(f"{FRAME_DIR}/f{j:04d}.png", dpi=DPI, facecolor="black")
        if j % 20 == 0:
            print(f"frame {j+1} (granule {i+1}/{len(files)})  {gtimes[i]}")
        j += 1
    print(f"rendered {j} frames")


if __name__ == "__main__":
    main()
