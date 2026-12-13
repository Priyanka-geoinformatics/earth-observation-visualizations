"""2023 North Atlantic marine-heatwave visualization, NASA-SVS style.

Flowing particles advected over mean OSCAR surface currents, colored by the daily
OISST sea-surface-temperature anomaly (cooler-than-normal -> warmer-than-normal),
over a dark Blue Marble globe with a slow camera move.  As the season advances
(June -> October 2023) a basin-wide warm anomaly blooms red.

Phases:
  simulate                 integrate particles over the mean current field -> memmaps
  render [A B]             render frames (all, or [A,B)) as PNGs
  test                    one representative frame -> frames/_test.png
  encode                  stitch PNGs -> output mp4 (h264_videotoolbox)

Always run with -I (reads downloaded data):
  python -I scripts/render_heatwave.py test
  python -I scripts/render_heatwave.py simulate
  python -I scripts/render_heatwave.py render
  python -I scripts/render_heatwave.py encode
"""
import os, sys, subprocess, datetime as dt
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.collections import LineCollection
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SST_NPZ   = os.path.join(HERE, "data", "sst", "sst_anom.npz")
CUR_NPZ   = os.path.join(HERE, "data", "oscar", "mean_currents.npz")
EARTH_PNG = os.path.join(HERE, "data", "basemap", "earth_hr.png")
FRAMES    = os.path.join(HERE, "frames", "seq")
SIM_DIR   = os.path.join(HERE, "frames", "sim")
OUT_MP4   = os.path.join(HERE, "output", "marine_heatwave_2023_1080p.mp4")
FFMPEG    = os.path.expanduser("~/miniconda3/envs/melissa_viz/bin/ffmpeg")

# ------------------------------------------------------------------ config
FPS      = 30
NFRAMES  = 1050                     # ~35 s
REGION   = dict(W=-82, E=12, S=8, N=68)

# particles
NP_PART  = 11000
HIST     = 22                       # trail length (frames) -> flowing streaks
SPEED_K  = 0.13                     # deg per (m/s) per frame (visible streaking)
AGE_MIN, AGE_MAX = 50, 150

# anomaly color scale (deg C): emphasize warm side
ANOM_VMIN, ANOM_VMAX = -2.5, 4.0
_ANOM_COLORS = ["#1b3a8f", "#3f78c6", "#8fc0e6", "#eef2f3",
                "#f7c05a", "#ef7d2e", "#d6341f", "#8c1414"]
ANOM_CMAP = LinearSegmentedColormap.from_list("sst_anom", _ANOM_COLORS, N=256)

OCEAN_DARK = "#07121f"
FG = "#eef2f6"

# camera keyframes: (frac, center_lon, center_lat, halfwidth_metres)
# halfwidth near Earth's radius (6.37e6 m) keeps the curved limb + space in view
CAM = [
    (0.00, -40.0, 46.0, 9.4e6),
    (0.40, -36.0, 47.0, 7.8e6),
    (0.75, -33.0, 48.0, 6.9e6),
    (1.00, -35.0, 47.0, 7.2e6),
]


def _smooth(a, b, t):
    t = min(max(t, 0.0), 1.0); t = t * t * (3 - 2 * t)
    return a + (b - a) * t


def camera_at(frac):
    for i in range(len(CAM) - 1):
        f0 = CAM[i][0]; f1 = CAM[i + 1][0]
        if f0 <= frac <= f1:
            t = (frac - f0) / max(f1 - f0, 1e-9)
            _, lo0, la0, w0 = CAM[i]; _, lo1, la1, w1 = CAM[i + 1]
            return _smooth(lo0, lo1, t), _smooth(la0, la1, t), _smooth(w0, w1, t)
    return CAM[-1][1:]


# ------------------------------------------------------------------ data
def load_sst():
    z = np.load(SST_NPZ, allow_pickle=True)
    return (z["lon"], z["lat"], z["times"], z["anom"])


def load_currents():
    z = np.load(CUR_NPZ)
    # stored as (lon, lat); transpose to (lat, lon) for RegularGridInterpolator
    return z["lon"], z["lat"], z["U"].T, z["V"].T


def frac_to_date(frac, times):
    """Map timeline fraction -> (date_string, anomaly field interpolated between days)."""
    pos = frac * (len(times) - 1)
    a = int(np.floor(pos)); b = min(a + 1, len(times) - 1); w = pos - a
    return a, b, w


# ------------------------------------------------------------------ simulate
def simulate():
    os.makedirs(SIM_DIR, exist_ok=True)
    lon, lat, U, V = load_currents()
    # fill nan currents with 0 so land/coast particles just stall then respawn
    Uf = np.nan_to_num(U, nan=0.0); Vf = np.nan_to_num(V, nan=0.0)
    fu = RegularGridInterpolator((lat, lon), Uf, bounds_error=False, fill_value=0.0)
    fv = RegularGridInterpolator((lat, lon), Vf, bounds_error=False, fill_value=0.0)

    np.random.seed(42)

    def rand_pos(n):
        return (np.random.uniform(REGION["W"], REGION["E"], n),
                np.random.uniform(REGION["S"], REGION["N"], n))

    plon, plat = rand_pos(NP_PART)
    age = np.random.randint(0, AGE_MAX, NP_PART)
    maxage = np.random.randint(AGE_MIN, AGE_MAX, NP_PART)

    pos = np.lib.format.open_memmap(f"{SIM_DIR}/pos.npy", mode="w+",
                                    dtype="f4", shape=(NFRAMES, NP_PART, 2))
    ages = np.lib.format.open_memmap(f"{SIM_DIR}/age.npy", mode="w+",
                                     dtype="i2", shape=(NFRAMES, NP_PART))
    for i in range(NFRAMES):
        pts = np.column_stack([plat, plon])
        u = fu(pts); v = fv(pts)
        spd = np.hypot(u, v)
        coslat = np.cos(np.radians(plat))
        plon = plon + u * SPEED_K / np.clip(coslat, 0.3, 1.0)
        plat = plat + v * SPEED_K
        age = age + 1
        dead = ((age > maxage) | (spd < 0.02) |
                (plon < REGION["W"]) | (plon > REGION["E"]) |
                (plat < REGION["S"]) | (plat > REGION["N"]))
        nd = int(dead.sum())
        if nd:
            nl, na = rand_pos(nd)
            plon[dead] = nl; plat[dead] = na
            age[dead] = 0; maxage[dead] = np.random.randint(AGE_MIN, AGE_MAX, nd)
        pos[i, :, 0] = plon; pos[i, :, 1] = plat
        ages[i] = age
        if i % 150 == 0:
            print(f"sim {i}/{NFRAMES}", flush=True)
    pos.flush(); ages.flush()
    print("SIM DONE", flush=True)


# ------------------------------------------------------------------ render
_earth = None
_sim = None
_sst = None


def _assets():
    global _earth, _sim, _sst
    if _earth is None:
        # darken the Blue Marble so the data layer + current streaks dominate
        _earth = (mpimg.imread(EARTH_PNG)[..., :3] * 0.42)
    if _sim is None:
        _sim = (np.load(f"{SIM_DIR}/pos.npy", mmap_mode="r"),
                np.load(f"{SIM_DIR}/age.npy", mmap_mode="r"))
    if _sst is None:
        _sst = load_sst()
    return _earth, _sim, _sst


def _anom_at(frac):
    _, _, (slon, slat, times, anom) = _assets()
    a, b, w = frac_to_date(frac, times)
    field = anom[a] if b == a else (1 - w) * anom[a] + w * anom[b]
    date = times[a] if w < 0.5 else times[b]
    return slon, slat, field, str(date)


def _trail_lc(ax, i, frac):
    (pos, age) = _assets()[1]
    slon, slat, field, _ = _anom_at(frac)
    fcol = RegularGridInterpolator((slat, slon), field,
                                   bounds_error=False, fill_value=np.nan)
    proj = ax.projection
    k0 = max(0, i - HIST + 1)
    frames = list(range(k0, i + 1))
    ages_now = age[i]
    xy = {}
    for f in frames:
        ll = np.asarray(pos[f])
        p = proj.transform_points(ccrs.PlateCarree(), ll[:, 0], ll[:, 1])
        xy[f] = p[:, :2]
    # per-particle color from anomaly at the current (newest) position
    cur = np.asarray(pos[i])
    cvals = fcol(np.column_stack([cur[:, 1], cur[:, 0]]))
    norm = Normalize(ANOM_VMIN, ANOM_VMAX)
    rgba_all = ANOM_CMAP(norm(cvals))            # (Np,4)
    # brighten the streaks so flows glow over the field (mix toward white)
    rgba_all[:, :3] = 0.35 + 0.65 * rgba_all[:, :3]

    segs, cols = [], []
    for sk in range(1, len(frames)):
        f_prev, f_cur = frames[sk - 1], frames[sk]
        back = i - f_prev
        valid = (ages_now >= back) & np.isfinite(cvals)
        a_pts = xy[f_prev][valid]; b_pts = xy[f_cur][valid]
        if len(a_pts) == 0:
            continue
        seg = np.stack([a_pts, b_pts], axis=1)
        # head of the trail bright, tail fades
        fade = max(1.0 - (back - 1) / HIST, 0.0)
        c = rgba_all[valid].copy()
        c[:, 3] = (0.15 + 0.85 * fade) * 0.9
        segs.append(seg); cols.append(c)
    if not segs:
        return None
    S = np.concatenate(segs, axis=0); C = np.concatenate(cols, axis=0)
    return LineCollection(S, colors=C, linewidths=0.9, zorder=7, capstyle="round")


def _make_ax(fig, clon, clat, halfwidth):
    proj = ccrs.Orthographic(clon, clat)
    ax = fig.add_axes([0, 0, 1, 1], projection=proj)
    hw = halfwidth; hh = hw * 9 / 16
    ax.set_xlim(-hw, hw); ax.set_ylim(-hh, hh)
    ax.set_facecolor("black")
    return ax


def _draw_base(ax, earth):
    ax.imshow(earth, origin="upper", extent=[-180, 180, -90, 90],
              transform=ccrs.PlateCarree(), zorder=0, regrid_shape=1400)
    # darken the ocean so the anomaly + particles read clearly
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor=OCEAN_DARK,
                   alpha=0.72, zorder=1)
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"),
                   edgecolor="#9aa3ad", linewidth=0.4, alpha=0.6, zorder=6)


def _overlays(fig, ax, date_str):
    # faint filled anomaly field under the particles
    pass


def render_one(i, test=False):
    earth, _, (slon, slat, times, anom) = _assets()
    norm = Normalize(ANOM_VMIN, ANOM_VMAX)
    out = f"{FRAMES}/_test.png" if test else f"{FRAMES}/f{i:05d}.png"
    if not test and os.path.exists(out):
        return out

    frac = i / (NFRAMES - 1)
    clon, clat, hw = camera_at(frac)
    sl, sla, field, date_str = _anom_at(frac)

    fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
    fig.patch.set_facecolor("black")
    ax = _make_ax(fig, clon, clat, hw)
    _draw_base(ax, earth)

    # smooth anomaly field as an RGBA image (ocean only; land -> transparent)
    rgba = ANOM_CMAP(norm(field))
    base_a = np.where(np.isfinite(field), 0.60, 0.0)
    # feather the data-box edges so the region doesn't show hard straight lines
    tap = 5.0
    tx = np.clip((sl - sl.min()) / tap, 0, 1) * np.clip((sl.max() - sl) / tap, 0, 1)
    ty = np.clip((sla - sla.min()) / tap, 0, 1) * np.clip((sla.max() - sla) / tap, 0, 1)
    rgba[..., 3] = base_a * (ty[:, None] * tx[None, :])
    ax.imshow(rgba, origin="lower",
              extent=[sl.min(), sl.max(), sla.min(), sla.max()],
              transform=ccrs.PlateCarree(), zorder=2,
              interpolation="bilinear", regrid_shape=1400)

    lc = _trail_lc(ax, i, frac)
    if lc is not None:
        ax.add_collection(lc)

    # ---- titles / credits / ticker / colorbar
    fig.text(0.02, 0.945, "The North Atlantic Marine Heatwave of 2023",
             color=FG, fontsize=30, weight="bold",
             path_effects=[pe.withStroke(linewidth=3, foreground="black")])
    fig.text(0.02, 0.905,
             "Ocean surface currents flowing, colored by sea surface "
             "temperature difference from the 1991–2020 normal",
             color=FG, fontsize=15,
             path_effects=[pe.withStroke(linewidth=2.5, foreground="black")])
    d = dt.datetime.strptime(date_str, "%Y-%m-%d")
    fig.text(0.02, 0.06, d.strftime("%d %B %Y"), color=FG, fontsize=24,
             weight="bold", family="DejaVu Sans Mono",
             path_effects=[pe.withStroke(linewidth=3, foreground="black")])
    fig.text(0.02, 0.03,
             "Sea surface temperature: NOAA Optimum Interpolation (OISST v2.1)   |   "
             "Surface currents: NASA/JPL OSCAR   |   Blue Marble: NASA Earth Observatory",
             color=FG, fontsize=10, alpha=0.82,
             path_effects=[pe.withStroke(linewidth=2, foreground="black")])

    # dark backing panel so the legend stays readable over any scene
    panel = fig.add_axes([0.725, 0.085, 0.255, 0.085]); panel.axis("off")
    panel.add_patch(plt.Rectangle((0, 0), 1, 1, transform=panel.transAxes,
                    facecolor="#060a10", alpha=0.55, edgecolor="none"))
    cax = fig.add_axes([0.745, 0.115, 0.205, 0.02])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=ANOM_CMAP),
                      cax=cax, orientation="horizontal", ticks=[-2, 0, 2, 4])
    cb.set_label("Sea surface temperature difference from normal (°C)",
                 color=FG, fontsize=10.5)
    cb.ax.xaxis.set_tick_params(color=FG, labelcolor=FG, labelsize=9)
    cb.outline.set_edgecolor("#8a929b")

    fig.savefig(out, facecolor="black")
    plt.close(fig)
    return out


def render_range(a, b):
    os.makedirs(FRAMES, exist_ok=True)
    for i in range(a, b):
        render_one(i)
        if i % 50 == 0:
            print(f"render {i}", flush=True)


def render_parallel(nprocs=None):
    from multiprocessing import Pool
    os.makedirs(FRAMES, exist_ok=True)
    nprocs = nprocs or max(1, (os.cpu_count() or 4) - 2)
    print(f"rendering {NFRAMES} frames on {nprocs} procs ...", flush=True)
    with Pool(nprocs) as p:
        for k, _ in enumerate(p.imap_unordered(render_one, range(NFRAMES),
                                               chunksize=4)):
            if k % 50 == 0:
                print(f"  done {k}/{NFRAMES}", flush=True)
    print("RENDER DONE", flush=True)


def encode():
    os.makedirs(os.path.dirname(OUT_MP4), exist_ok=True)
    cmd = [FFMPEG, "-y", "-framerate", str(FPS),
           "-i", f"{FRAMES}/f%05d.png",
           "-c:v", "h264_videotoolbox", "-b:v", "14M", "-pix_fmt", "yuv420p",
           "-vf", "scale=1920:1080", OUT_MP4]
    subprocess.run(cmd, check=True)
    print("DONE ->", OUT_MP4)


if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    cmd = sys.argv[1] if len(sys.argv) > 1 else "test"
    if cmd == "simulate":
        simulate()
    elif cmd == "test":
        # pick a peak-season frame (~early September)
        _assets()
        print("wrote", render_one(int(NFRAMES * 0.65), test=True))
    elif cmd == "render":
        if len(sys.argv) >= 4:
            render_range(int(sys.argv[2]), int(sys.argv[3]))
        else:
            render_parallel()
    elif cmd == "encode":
        encode()
