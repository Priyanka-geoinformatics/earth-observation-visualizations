"""NASA-SVS-style Hurricane Melissa with an animated camera push-in on Jamaica.
Earth texture + merged-IR clouds + GPM IMERG rainfall + storm track; the view
starts wide (globe) and smoothly zooms to Jamaica, reaching tightest at landfall.

  python -I scripts/build_globe_zoom.py --test   # wide + zoomed sample frames
  python -I scripts/build_globe_zoom.py           # all frames -> frames_zoom/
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
CENTER = (-77.3, 18.1)                 # Jamaica
HW_WIDE = 5.9e6                        # start half-width (m) -> globe
HW_TIGHT = 1.25e6                      # end half-width (m) -> Jamaica close-up
ZOOM_START, ZOOM_STOP = 0.33, 0.80    # normalized time window of the push-in
EXTENT = [-110, -38, -8, 44]
BOX = dict(lon=(-92, -60), lat=(6, 30))
IMERG_DIR = "data/imerg"
TRACK_CSV = "data/track/melissa_track.csv"
CLOUDS_NPZ = "data/mergir/clouds.npz"
EARTH_PNG = "data/basemap/earth_hr.png"
EARTH_FALLBACK = "data/basemap/earth.png"
FRAME_DIR = "frames_zoom"
OUT_MP4 = "output/melissa_jamaica_zoom.mp4"
FPS = 14
DPI = 100
FIGSIZE = (19.2, 10.8)

_LEVELS = [0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50]
_COLORS = ["#1a9c54", "#4fb848", "#8fd14a", "#c6e24a", "#f2e23a",
           "#f7b32e", "#f2821f", "#e8511c", "#d62f2f", "#9e1a2f"]
CMAP = LinearSegmentedColormap.from_list("imerg_gr", _COLORS, N=256)
CMAP.set_under((0, 0, 0, 0))
NORM = BoundaryNorm(_LEVELS, ncolors=256, extend="max")
TB_CLEAR, TB_COLD = 288.0, 205.0


def load_track():
    rows = list(csv.DictReader(open(TRACK_CSV)))
    times = np.array([dt.datetime.strptime(r["time_utc"], "%Y-%m-%dT%H:%M") for r in rows])
    lat = np.array([float(r["lat"]) for r in rows]); lon = np.array([float(r["lon"]) for r in rows])
    vmax = np.array([float(r["vmax_kt"]) for r in rows]); labels = [r["label"] for r in rows]
    changes, prev = [], None
    for i, lab in enumerate(labels):
        if lab != prev:
            changes.append(i); prev = lab
    return times, lat, lon, vmax, labels, changes


def granule_time(path):
    b = os.path.basename(path)
    return dt.datetime.strptime(b.split(".3IMERG.")[1][:8] + b.split("-S")[1][:6], "%Y%m%d%H%M%S")


def read_precip(path, ilon, ilat):
    try:
        with h5py.File(path, "r") as h:
            p = h["Grid"]["precipitation"][0]
        sub = p[ilon[0]:ilon[-1] + 1, ilat[0]:ilat[-1] + 1]
        return np.where(sub < 0, np.nan, sub).T
    except (OSError, KeyError):
        return None


def cloud_rgba(tb_slice):
    tb = tb_slice.astype(float); tb[tb < 0] = np.nan
    norm = np.clip((TB_CLEAR - tb) / (TB_CLEAR - TB_COLD), 0, 1)
    alpha = np.clip(norm * 1.3, 0, 0.93); gray = 0.82 + 0.18 * norm
    rgba = np.empty(tb.shape + (4,), float)
    rgba[..., 0] = gray; rgba[..., 1] = gray; rgba[..., 2] = np.clip(gray + 0.03, 0, 1)
    rgba[..., 3] = np.where(np.isnan(tb), 0.0, alpha)
    return rgba


def smoothstep(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def main():
    test = "--test" in sys.argv
    os.makedirs(FRAME_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(OUT_MP4), exist_ok=True)

    files = sorted(glob.glob(f"{IMERG_DIR}/*.HDF5"))
    N = len(files)
    with h5py.File(files[0], "r") as h:
        lon = h["Grid"]["lon"][:]; lat = h["Grid"]["lat"][:]
    ilon = np.where((lon >= BOX["lon"][0]) & (lon <= BOX["lon"][1]))[0]
    ilat = np.where((lat >= BOX["lat"][0]) & (lat <= BOX["lat"][1]))[0]
    sub_lon, sub_lat = lon[ilon], lat[ilat]

    times, tlat, tlon, tvmax, labels, changes = load_track()
    base = np.datetime64("2025-10-01T00:00")
    tepoch = np.array([(np.datetime64(t) - base) / np.timedelta64(1, "s") for t in times])

    ctb = clon = clat = cepoch = None
    if os.path.exists(CLOUDS_NPZ):
        cz = np.load(CLOUDS_NPZ, allow_pickle=True)
        ctb, clon, clat = cz["tb"], cz["lon"], cz["lat"]
        ctimes = [dt.datetime.strptime(str(s), "%Y-%m-%dT%H:%M") for s in cz["times"]]
        cepoch = np.array([(np.datetime64(t) - base) / np.timedelta64(1, "s") for t in ctimes])

    proj = ccrs.Orthographic(CENTER[0], CENTER[1])
    ratio = FIGSIZE[1] / FIGSIZE[0]
    fig = plt.figure(figsize=FIGSIZE, dpi=DPI)
    fig.patch.set_facecolor("black")
    ax = plt.axes([0, 0, 1, 1], projection=proj)
    ax.set_facecolor("black")

    earth_src = EARTH_PNG if os.path.exists(EARTH_PNG) else EARTH_FALLBACK
    import matplotlib.image as mpimg
    earth = mpimg.imread(earth_src)
    ax.imshow(earth, origin="upper", extent=[-180, 180, -90, 90],
              transform=ccrs.PlateCarree(), zorder=0, interpolation="bilinear")
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"),
                   edgecolor="#8e97a0", linewidth=0.45, alpha=0.6, zorder=3)

    cloud_im = None
    if ctb is not None:
        cloud_im = ax.imshow(cloud_rgba(ctb[0]), origin="lower",
                             extent=[clon.min(), clon.max(), clat.min(), clat.max()],
                             transform=ccrs.PlateCarree(), zorder=1,
                             interpolation="bilinear")

    mesh = ax.pcolormesh(sub_lon, sub_lat, np.full((sub_lat.size, sub_lon.size), np.nan),
                         cmap=CMAP, norm=NORM, shading="gouraud", zorder=2,
                         transform=ccrs.PlateCarree())
    (trackline,) = ax.plot([], [], color="white", lw=1.8, alpha=0.95, zorder=4,
                           transform=ccrs.PlateCarree())
    (dot,) = ax.plot([], [], marker="o", color="white", markersize=8,
                     markeredgecolor="black", zorder=5, transform=ccrs.PlateCarree())
    jam = ax.text(CENTER[0], CENTER[1] + 1.3, "JAMAICA", color="white", fontsize=14,
                  weight="bold", ha="center", va="center", zorder=6, alpha=0.0,
                  transform=ccrs.PlateCarree(),
                  path_effects=[pe.withStroke(linewidth=2.5, foreground="black")])
    catlabels = []
    ticker = fig.text(0.02, 0.05, "", color="#f2f2f2", fontsize=20, family="monospace",
                      weight="bold", path_effects=[pe.withStroke(linewidth=3, foreground="black")])

    gtimes = [granule_time(f) for f in files]

    def zoom_hw(i):
        frac = i / (N - 1)
        s = smoothstep((frac - ZOOM_START) / (ZOOM_STOP - ZOOM_START))
        return HW_WIDE + (HW_TIGHT - HW_WIDE) * s, s

    def render(i):
        ft = gtimes[i]
        sub = read_precip(files[i], ilon, ilat)
        if sub is None:
            return False
        hw, s = zoom_hw(i)
        ax.set_xlim(-hw, hw); ax.set_ylim(-hw * ratio, hw * ratio)
        te = (np.datetime64(ft) - base) / np.timedelta64(1, "s")
        if cloud_im is not None:
            k = int(np.argmin(np.abs(cepoch - te)))
            cloud_im.set_data(cloud_rgba(ctb[k]))
        mesh.set_array(sub.ravel())
        clon_ = float(np.interp(te, tepoch, tlon)); clat_ = float(np.interp(te, tepoch, tlat))
        mask = times <= ft
        trackline.set_data(list(tlon[mask]) + [clon_], list(tlat[mask]) + [clat_])
        dot.set_data([clon_], [clat_])
        jam.set_alpha(float(s) * 0.9)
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
        for tag, idx in [("wide", int(0.15 * N)), ("mid", int(0.6 * N)), ("tight", N - 20)]:
            if render(idx):
                fig.savefig(f"{FRAME_DIR}/_test_{tag}.png", dpi=DPI, facecolor="black")
                print(f"wrote _test_{tag}.png  {gtimes[idx]}")
        return

    j = 0
    for i in range(N):
        if not render(i):
            continue
        fig.savefig(f"{FRAME_DIR}/f{j:04d}.png", dpi=DPI, facecolor="black")
        if j % 20 == 0:
            print(f"frame {j+1}/{N}  {gtimes[i]}")
        j += 1
    print(f"rendered {j} frames")


if __name__ == "__main__":
    main()
