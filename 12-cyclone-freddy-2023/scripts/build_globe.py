"""NASA-SVS-style GLOBE for Cyclone Freddy (2023): realistic Earth texture +
merged-IR cloud layer + green->red GPM IMERG rainfall + white storm track, with
a camera that FOLLOWS the storm (Freddy crosses ~87 deg of longitude, so a fixed
orthographic view can't hold it). Each frame recenters the Orthographic globe on
the smoothed storm position.

  python -I scripts/build_globe.py --test   # a few sample frames -> frames_globe/_testNN.png
  python -I scripts/build_globe.py           # all frames -> frames_globe/
Reads downloaded data; always run with -I.
"""
import os, sys, glob, csv, datetime as dt
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
import matplotlib.patheffects as pe
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# ------------------------------------------------------------------ config
HALFWIDTH = 2.7e6          # half-width of view in metres (~5400 km across)
ZOOM_IN_AT_PEAK = True     # gently zoom toward peak intensity
TRACK_CSV = "data/track/freddy_track.csv"
IMERG_DIR = "data/imerg"
CLOUDS_NPZ = "data/mergir/clouds.npz"
EARTH_PNG = "data/basemap/earth.png"
FRAME_DIR = "frames_globe"
FPS = 14
DPI = 100
FIGSIZE = (19.2, 10.8)
EARTH_REGRID = 900         # lower = faster base-earth redraw per frame

# precip read box: must cover the whole track band (storm moves through it)
BOX = dict(lon=(20, 128), lat=(-32, -2))

# geographic labels (name, lon, lat) — culled when off-view
PLACES = [
    ("MADAGASCAR", 46.9, -19.5), ("MOZAMBIQUE", 35.0, -18.3),
    ("MALAWI", 34.3, -13.3), ("ZIMBABWE", 29.8, -19.0),
    ("TANZANIA", 34.8, -6.4), ("MAURITIUS", 57.6, -20.3),
    ("RÉUNION", 55.5, -21.3), ("AUSTRALIA", 122.0, -19.5),
    ("INDONESIA", 118.0, -4.0),
]

_LEVELS = [0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50]
_COLORS = ["#1a9c54", "#4fb848", "#8fd14a", "#c6e24a", "#f2e23a",
           "#f7b32e", "#f2821f", "#e8511c", "#d62f2f", "#9e1a2f"]
CMAP = LinearSegmentedColormap.from_list("imerg_gr", _COLORS, N=256)
CMAP.set_under((0, 0, 0, 0))
NORM = BoundaryNorm(_LEVELS, ncolors=256, extend="max")
TB_CLEAR, TB_COLD = 288.0, 205.0
BASE_EPOCH = np.datetime64("2023-02-04T00:00")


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


def epoch(times):
    return np.array([(np.datetime64(t) - BASE_EPOCH) / np.timedelta64(1, "s") for t in times])


def smooth(x, k=5):
    if len(x) < 3:
        return x
    kern = np.ones(k) / k
    return np.convolve(np.pad(x, k // 2, mode="edge"), kern, mode="valid")[:len(x)]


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
    rgba[..., 0] = gray; rgba[..., 1] = gray
    rgba[..., 2] = np.clip(gray + 0.03, 0, 1)
    rgba[..., 3] = np.where(np.isnan(tb), 0.0, alpha)
    return rgba


def main():
    test = "--test" in sys.argv
    os.makedirs(FRAME_DIR, exist_ok=True)

    files = sorted(glob.glob(f"{IMERG_DIR}/*.HDF5"))
    if not files:
        raise SystemExit("no IMERG granules yet in data/imerg/")
    with h5py.File(files[0], "r") as h:
        lon = h["Grid"]["lon"][:]; lat = h["Grid"]["lat"][:]
    ilon = np.where((lon >= BOX["lon"][0]) & (lon <= BOX["lon"][1]))[0]
    ilat = np.where((lat >= BOX["lat"][0]) & (lat <= BOX["lat"][1]))[0]
    sub_lon, sub_lat = lon[ilon], lat[ilat]

    times, tlat, tlon, tvmax, labels, changes = load_track()
    tepoch = epoch(times)
    # smoothed camera path (so the globe glides instead of jittering)
    cam_lon = smooth(tlon, 5); cam_lat = smooth(tlat, 5)

    earth = mpimg.imread(EARTH_PNG) if os.path.exists(EARTH_PNG) else None

    clouds = None
    if os.path.exists(CLOUDS_NPZ) and "--no-clouds" not in sys.argv:
        cz = np.load(CLOUDS_NPZ, allow_pickle=True)
        ctb, clon, clat = cz["tb"], cz["lon"], cz["lat"]
        ctimes = np.array([dt.datetime.strptime(str(s), "%Y-%m-%dT%H:%M") for s in cz["times"]])
        clouds = (ctb, clon, clat, epoch(ctimes))
        print(f"clouds loaded: {ctb.shape}")

    gtimes = [granule_time(f) for f in files]
    peak_epoch = epoch([times[int(np.argmax(tvmax))]])[0]

    fig = plt.figure(figsize=FIGSIZE, dpi=DPI)
    fig.patch.set_facecolor("black")

    def render(i, outpath):
        ft = gtimes[i]
        te = (np.datetime64(ft) - BASE_EPOCH) / np.timedelta64(1, "s")
        if te < tepoch[0] - 3600 or te > tepoch[-1] + 3600:
            return False
        sub = read_precip(files[i], ilon, ilat)
        if sub is None:
            return False
        clon_c = float(np.interp(te, tepoch, cam_lon))
        clat_c = float(np.interp(te, tepoch, cam_lat))
        clon_s = float(np.interp(te, tepoch, tlon))
        clat_s = float(np.interp(te, tepoch, tlat))

        hw = HALFWIDTH
        if ZOOM_IN_AT_PEAK:
            # zoom from 1.15x -> 0.82x of HALFWIDTH, closest near peak intensity
            frac = np.clip(abs(te - peak_epoch) / (10 * 86400), 0, 1)
            hw = HALFWIDTH * (0.82 + 0.33 * frac)
        hh = hw * FIGSIZE[1] / FIGSIZE[0]

        fig.clf()
        proj = ccrs.Orthographic(clon_c, clat_c)
        ax = fig.add_axes([0, 0, 1, 1], projection=proj)
        ax.set_xlim(-hw, hw); ax.set_ylim(-hh, hh)
        ax.set_facecolor("black")

        if earth is not None:
            ax.imshow(earth, origin="upper", extent=[-180, 180, -90, 90],
                      transform=ccrs.PlateCarree(), zorder=0, regrid_shape=EARTH_REGRID)
        else:
            ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor="#24435e", zorder=0)
            ax.stock_img()
        ax.add_feature(cfeature.COASTLINE.with_scale("50m"),
                       edgecolor="#8e97a0", linewidth=0.3, alpha=0.5, zorder=3)
        ax.gridlines(color="white", alpha=0.18, linewidth=0.4, zorder=3)

        if clouds is not None:
            ctb, clon, clat, cepoch = clouds
            k = int(np.argmin(np.abs(cepoch - te)))
            ax.imshow(cloud_rgba(ctb[k]), origin="lower",
                      extent=[clon.min(), clon.max(), clat.min(), clat.max()],
                      transform=ccrs.PlateCarree(), zorder=1, regrid_shape=1100)

        ax.pcolormesh(sub_lon, sub_lat, sub, cmap=CMAP, norm=NORM,
                      shading="gouraud", zorder=2, transform=ccrs.PlateCarree())

        mask = times <= ft
        ax.plot(list(tlon[mask]) + [clon_s], list(tlat[mask]) + [clat_s],
                color="white", lw=1.8, alpha=0.95, zorder=4, transform=ccrs.PlateCarree())
        ax.plot([clon_s], [clat_s], marker="o", color="white", markersize=8,
                markeredgecolor="black", zorder=5, transform=ccrs.PlateCarree())

        # category-change markers along the past track
        for ci, idx in enumerate(changes):
            if times[idx] <= ft:
                dx = 0.5 if ci % 2 == 0 else -1.1
                dy = 0.6 + (ci % 3) * 0.9
                ax.text(tlon[idx] + dx, tlat[idx] + dy, labels[idx], color="white",
                        fontsize=11, weight="bold", zorder=6, transform=ccrs.PlateCarree(),
                        path_effects=[pe.withStroke(linewidth=2.5, foreground="black")])

        # geographic place labels (near the current view only)
        for name, plon, plat in PLACES:
            if abs(plon - clon_c) < 34 and abs(plat - clat_c) < 24:
                ax.text(plon, plat, name, color="white", fontsize=13, weight="bold",
                        ha="center", va="center", zorder=6, transform=ccrs.PlateCarree(),
                        path_effects=[pe.withStroke(linewidth=2.5, foreground="black")])

        fig.text(0.02, 0.05, ft.strftime("%d %b %Y  %H:%M"), color="#f2f2f2",
                 fontsize=20, family="monospace", weight="bold",
                 path_effects=[pe.withStroke(linewidth=3, foreground="black")])
        # intensity readout (bottom-right, like the SVS flyovers)
        vnow = float(np.interp(te, tepoch, tvmax))
        fig.text(0.98, 0.05, f"{vnow*1.15078:.0f} mph", color="#f2f2f2", ha="right",
                 fontsize=20, family="monospace", weight="bold",
                 path_effects=[pe.withStroke(linewidth=3, foreground="black")])
        fig.savefig(outpath, dpi=DPI, facecolor="black")
        return True

    if test:
        # a handful of representative moments across the life cycle
        targets = [dt.datetime(2023, 2, 8, 0), dt.datetime(2023, 2, 19, 0),
                   dt.datetime(2023, 2, 22, 0), dt.datetime(2023, 3, 11, 0)]
        for n, tg in enumerate(targets):
            order = sorted(range(len(gtimes)), key=lambda k: abs(gtimes[k] - tg))
            for k in order:
                if render(k, f"{FRAME_DIR}/_test{n:02d}.png"):
                    print(f"wrote {FRAME_DIR}/_test{n:02d}.png for {gtimes[k]}")
                    break
        return

    j = 0
    for i in range(len(files)):
        if render(i, f"{FRAME_DIR}/f{j:04d}.png"):
            if j % 20 == 0:
                print(f"frame {j+1} (granule {i+1}/{len(files)})  {gtimes[i]}")
            j += 1
    print(f"rendered {j} frames")


if __name__ == "__main__":
    main()
