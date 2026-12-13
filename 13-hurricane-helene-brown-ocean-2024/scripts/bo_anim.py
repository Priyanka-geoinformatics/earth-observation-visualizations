"""Brown Ocean / Helene animation engine.

Two phases:
  simulate  -> integrate wind particles over the whole timeline, save positions+age memmaps
  render A B -> render frames [A,B) as PNGs (basemap, soil, rain, particle trails, labels, clock)

Particle state is precomputed once so frames can be rendered in parallel.
"""
import sys, os, datetime as dt, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import cartopy.crs as ccrs
from scipy.interpolate import RegularGridInterpolator

HERE = "/Users/priyankashukla/Documents/miscellaneous/brown_ocean_helene"
sys.path.insert(0, HERE + "/scripts")
import bo_render as R
from bo_data import get_imerg, get_wind, get_soil, DOMAIN

# ---------------- timeline / config ----------------
FPS       = 30
T0        = dt.datetime(2024, 9, 24, 0, 0)
T1        = dt.datetime(2024, 9, 29, 12, 0)
NFRAMES   = 1980                      # 66 s
FRAMES_DIR = HERE + "/frames/seq"
SIM_DIR    = HERE + "/frames/sim"

NP_PART   = 4500                      # number of wind particles
HIST      = 7                         # trail length (frames)
SPEED_K   = 0.0038                    # deg per (m/s) per frame
AGE_MIN, AGE_MAX = 35, 95

# camera keyframes: (fraction, center_lon, center_lat, width_deg)
CAM = [
    (0.00, -88.0, 30.5, 33.0),
    (0.35, -85.0, 30.0, 27.0),
    (0.57, -84.0, 32.3, 24.0),
    (0.78, -84.0, 34.3, 24.0),
    (1.00, -86.0, 33.0, 32.0),
]

def _smooth(a, b, t):
    t = min(max(t, 0.0), 1.0); t = t*t*(3-2*t)
    return a + (b-a)*t

def camera_at(frac):
    for i in range(len(CAM)-1):
        f0, *_ = CAM[i]; f1, *_ = CAM[i+1]
        if f0 <= frac <= f1:
            t = (frac-f0)/max(f1-f0, 1e-9)
            _, lo0, la0, w0 = CAM[i]; _, lo1, la1, w1 = CAM[i+1]
            return (_smooth(lo0, lo1, t), _smooth(la0, la1, t), _smooth(w0, w1, t))
    return CAM[-1][1:]

def time_at(i):
    frac = i/(NFRAMES-1)
    return T0 + (T1-T0)*frac

# ---------------- particle simulation ----------------
def _wind_interp(t):
    la, lo, U, V = get_wind(t)
    fu = RegularGridInterpolator((la, lo), U, bounds_error=False, fill_value=0.0)
    fv = RegularGridInterpolator((la, lo), V, bounds_error=False, fill_value=0.0)
    return fu, fv

def _rand_pos(n):
    lon = np.random.uniform(DOMAIN["W"], DOMAIN["E"], n)
    lat = np.random.uniform(DOMAIN["S"], DOMAIN["N"], n)
    return lon, lat

def simulate():
    os.makedirs(SIM_DIR, exist_ok=True)
    np.random.seed(42)
    lon, lat = _rand_pos(NP_PART)
    age = np.random.randint(0, AGE_MAX, NP_PART)
    maxage = np.random.randint(AGE_MIN, AGE_MAX, NP_PART)
    pos = np.lib.format.open_memmap(f"{SIM_DIR}/pos.npy", mode="w+",
                                    dtype="f4", shape=(NFRAMES, NP_PART, 2))
    ages = np.lib.format.open_memmap(f"{SIM_DIR}/age.npy", mode="w+",
                                     dtype="i2", shape=(NFRAMES, NP_PART))
    for i in range(NFRAMES):
        t = time_at(i)
        fu, fv = _wind_interp(t)
        pts = np.column_stack([lat, lon])
        u = fu(pts); v = fv(pts)
        spd = np.hypot(u, v)
        coslat = np.cos(np.radians(lat))
        lon = lon + u*SPEED_K/np.clip(coslat, 0.3, 1.0)
        lat = lat + v*SPEED_K
        age = age + 1
        dead = ((age > maxage) | (spd < 0.4) |
                (lon < DOMAIN["W"]) | (lon > DOMAIN["E"]) |
                (lat < DOMAIN["S"]) | (lat > DOMAIN["N"]))
        nd = int(dead.sum())
        if nd:
            nl, na = _rand_pos(nd)
            lon[dead] = nl; lat[dead] = na
            age[dead] = 0
            maxage[dead] = np.random.randint(AGE_MIN, AGE_MAX, nd)
        pos[i, :, 0] = lon; pos[i, :, 1] = lat
        ages[i] = age
        if i % 200 == 0:
            print(f"sim {i}/{NFRAMES}", flush=True)
    pos.flush(); ages.flush()
    print("SIM DONE", flush=True)

# ---------------- rendering ----------------
_pos = _age = None
def _load_sim():
    global _pos, _age
    if _pos is None:
        _pos = np.load(f"{SIM_DIR}/pos.npy", mmap_mode="r")
        _age = np.load(f"{SIM_DIR}/age.npy", mmap_mode="r")
    return _pos, _age

def _trail_segments(ax, i):
    """Build projected line segments + per-segment alpha for particle trails at frame i."""
    pos, age = _load_sim()
    proj = ax.projection
    k0 = max(0, i-HIST+1)
    frames = list(range(k0, i+1))               # oldest..newest
    ages_now = age[i]                           # (Np,)
    segs, alphas = [], []
    # precompute projected positions for the needed frames
    xy = {}
    for f in frames:
        ll = np.asarray(pos[f])                  # (Np,2) lon,lat
        p = proj.transform_points(ccrs.PlateCarree(), ll[:, 0], ll[:, 1])
        xy[f] = p[:, :2]
    for seg_k in range(1, len(frames)):          # segment between frames[seg_k-1] and [seg_k]
        f_prev, f_cur = frames[seg_k-1], frames[seg_k]
        back = (i - f_prev)                       # how many frames back the older point is
        valid = ages_now >= back                  # trail contiguous (not respawned)
        a = xy[f_prev][valid]; b = xy[f_cur][valid]
        if len(a) == 0:
            continue
        seg = np.stack([a, b], axis=1)
        segs.append(seg)
        fade = 1.0 - (back-1)/HIST
        alphas.append(np.full(len(a), max(fade, 0.0)))
    if not segs:
        return None
    S = np.concatenate(segs, axis=0)
    A = np.concatenate(alphas) * 0.9
    colors = np.zeros((len(A), 4)); colors[:, :3] = 0.93; colors[:, 3] = A
    lc = LineCollection(S, colors=colors, linewidths=0.9, zorder=7,
                        capstyle="round")
    return lc

def render_range(a, b):
    os.makedirs(FRAMES_DIR, exist_ok=True)
    for i in range(a, b):
        t = time_at(i)
        clon, clat, width = camera_at(i/(NFRAMES-1))
        fig = plt.figure(figsize=(16, 9), dpi=120); fig.patch.set_facecolor("black")
        ax = R.make_ax(fig)
        R.set_camera(ax, clon, clat, width)
        R.draw_base(ax)
        la, lo, soil = get_soil(t); R.draw_soil(ax, la, lo, soil)
        R.draw_borders(ax)
        la, lo, p = get_imerg(t);   R.draw_precip(ax, la, lo, p)
        lc = _trail_segments(ax, i)
        if lc is not None:
            ax.add_collection(lc)
        R.draw_labels(ax, cities=True)
        R.draw_timestamp(fig, t)
        R.add_colorbars(fig)
        fig.savefig(f"{FRAMES_DIR}/f{i:05d}.png", facecolor="black")
        plt.close(fig)
        if i % 50 == 0:
            print(f"render {i}", flush=True)

if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    if sys.argv[1] == "simulate":
        simulate()
    elif sys.argv[1] == "render":
        render_range(int(sys.argv[2]), int(sys.argv[3]))
