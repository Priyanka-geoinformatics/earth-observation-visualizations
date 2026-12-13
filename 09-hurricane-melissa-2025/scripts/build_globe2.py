"""NASA-SVS-style GLOBE v2 for Hurricane Melissa: realistic Earth texture +
merged-IR cloud layer + green->red GPM IMERG rainfall + white storm track.

  python -I scripts/build_globe2.py --test   # one frame -> frames_globe2/_test.png
  python -I scripts/build_globe2.py           # all frames -> frames_globe2/
Reads downloaded data; always run with -I.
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
CENTER = (-74.0, 16.0)
HALFWIDTH = 5.9e6
EXTENT = [-110, -38, -8, 44]          # for culling off-globe labels
BOX = dict(lon=(-92, -60), lat=(6, 30))
IMERG_DIR = "data/imerg"
TRACK_CSV = "data/track/melissa_track.csv"
CLOUDS_NPZ = "data/mergir/clouds.npz"
EARTH_PNG = "data/basemap/earth.png"
FRAME_DIR = "frames_globe2"
OUT_MP4 = "output/melissa_globe_clouds.mp4"
FPS = 14
DPI = 100
FIGSIZE = (19.2, 10.8)

_LEVELS = [0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50]
_COLORS = ["#1a9c54", "#4fb848", "#8fd14a", "#c6e24a", "#f2e23a",
           "#f7b32e", "#f2821f", "#e8511c", "#d62f2f", "#9e1a2f"]
CMAP = LinearSegmentedColormap.from_list("imerg_gr", _COLORS, N=256)
CMAP.set_under((0, 0, 0, 0))
NORM = BoundaryNorm(_LEVELS, ncolors=256, extend="max")

# cloud mapping (brightness temperature K -> white, semi-transparent)
TB_CLEAR, TB_COLD = 288.0, 205.0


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
    return dt.datetime.strptime(b.split(".3IMERG.")[1][:8] + b.split("-S")[1][:6],
                                "%Y%m%d%H%M%S")


def read_precip(path, ilon, ilat):
    try:
        with h5py.File(path, "r") as h:
            p = h["Grid"]["precipitation"][0]
        sub = p[ilon[0]:ilon[-1] + 1, ilat[0]:ilat[-1] + 1]
        return np.where(sub < 0, np.nan, sub).T
    except (OSError, KeyError):
        return None


def cloud_rgba(tb_slice):
    tb = tb_slice.astype(float)
    tb[tb < 0] = np.nan
    norm = np.clip((TB_CLEAR - tb) / (TB_CLEAR - TB_COLD), 0, 1)
    alpha = np.clip(norm * 1.3, 0, 0.93)
    gray = 0.82 + 0.18 * norm
    rgba = np.empty(tb.shape + (4,), float)
    rgba[..., 0] = gray
    rgba[..., 1] = gray
    rgba[..., 2] = np.clip(gray + 0.03, 0, 1)
    rgba[..., 3] = np.where(np.isnan(tb), 0.0, alpha)
    return rgba


def main():
    test = "--test" in sys.argv
    os.makedirs(FRAME_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(OUT_MP4), exist_ok=True)

    files = sorted(glob.glob(f"{IMERG_DIR}/*.HDF5"))
    with h5py.File(files[0], "r") as h:
        lon = h["Grid"]["lon"][:]; lat = h["Grid"]["lat"][:]
    ilon = np.where((lon >= BOX["lon"][0]) & (lon <= BOX["lon"][1]))[0]
    ilat = np.where((lat >= BOX["lat"][0]) & (lat <= BOX["lat"][1]))[0]
    sub_lon, sub_lat = lon[ilon], lat[ilat]

    times, tlat, tlon, tvmax, labels, changes = load_track()
    base = np.datetime64("2025-10-01T00:00")
    tepoch = np.array([(np.datetime64(t) - base) / np.timedelta64(1, "s") for t in times])

    # clouds
    clouds = None
    if os.path.exists(CLOUDS_NPZ):
        cz = np.load(CLOUDS_NPZ, allow_pickle=True)
        ctb, clon, clat = cz["tb"], cz["lon"], cz["lat"]
        ctimes = np.array([dt.datetime.strptime(str(s), "%Y-%m-%dT%H:%M") for s in cz["times"]])
        cepoch = np.array([(np.datetime64(t) - base) / np.timedelta64(1, "s") for t in ctimes])
        clouds = (ctb, clon, clat, cepoch)
        print(f"clouds loaded: {ctb.shape}")

    proj = ccrs.Orthographic(CENTER[0], CENTER[1])
    fig = plt.figure(figsize=FIGSIZE, dpi=DPI)
    fig.patch.set_facecolor("black")
    ax = plt.axes([0, 0, 1, 1], projection=proj)
    hw = HALFWIDTH; hh = hw * FIGSIZE[1] / FIGSIZE[0]
    ax.set_xlim(-hw, hw); ax.set_ylim(-hh, hh)
    ax.set_facecolor("black")

    # base Earth
    if os.path.exists(EARTH_PNG):
        import matplotlib.image as mpimg
        earth = mpimg.imread(EARTH_PNG)
        ax.imshow(earth, origin="upper", extent=[-180, 180, -90, 90],
                  transform=ccrs.PlateCarree(), zorder=0, regrid_shape=1600)
    else:
        ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor="#24435e", zorder=0)
        ax.stock_img()
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"),
                   edgecolor="#8e97a0", linewidth=0.3, alpha=0.5, zorder=3)

    # cloud layer artist
    cloud_im = None
    if clouds is not None:
        ctb, clon, clat, cepoch = clouds
        cloud_im = ax.imshow(cloud_rgba(ctb[0]), origin="lower",
                             extent=[clon.min(), clon.max(), clat.min(), clat.max()],
                             transform=ccrs.PlateCarree(), zorder=1, regrid_shape=1200)

    mesh = ax.pcolormesh(sub_lon, sub_lat,
                         np.full((sub_lat.size, sub_lon.size), np.nan),
                         cmap=CMAP, norm=NORM, shading="gouraud", zorder=2,
                         transform=ccrs.PlateCarree())
    (trackline,) = ax.plot([], [], color="white", lw=1.8, alpha=0.95, zorder=4,
                           transform=ccrs.PlateCarree())
    (dot,) = ax.plot([], [], marker="o", color="white", markersize=8,
                     markeredgecolor="black", zorder=5, transform=ccrs.PlateCarree())
    catlabels = []
    ticker = fig.text(0.02, 0.05, "", color="#f2f2f2", fontsize=20, family="monospace",
                      weight="bold", path_effects=[pe.withStroke(linewidth=3, foreground="black")])

    gtimes = [granule_time(f) for f in files]

    def render(i):
        ft = gtimes[i]
        sub = read_precip(files[i], ilon, ilat)
        if sub is None:
            return False
        te = (np.datetime64(ft) - base) / np.timedelta64(1, "s")
        if cloud_im is not None:
            ctb, clon, clat, cepoch = clouds
            k = int(np.argmin(np.abs(cepoch - te)))
            cloud_im.set_data(cloud_rgba(ctb[k]))
        mesh.set_array(sub.ravel())
        clon_ = float(np.interp(te, tepoch, tlon)); clat_ = float(np.interp(te, tepoch, tlat))
        mask = times <= ft
        trackline.set_data(list(tlon[mask]) + [clon_], list(tlat[mask]) + [clat_])
        dot.set_data([clon_], [clat_])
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
        fig.savefig(f"{FRAME_DIR}/_test.png", dpi=DPI, facecolor="black")
        print(f"wrote {FRAME_DIR}/_test.png for {gtimes[i]}")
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
