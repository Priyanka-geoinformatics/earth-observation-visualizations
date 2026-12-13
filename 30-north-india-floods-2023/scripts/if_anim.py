"""North India flood animation engine (2-phase wind particles + temp globe + rain gauge).

  simulate     -> integrate wind particles over the timeline, save pos/age memmaps
  render A B   -> render frames [A,B): temperature + terrain + SoI borders + graticule
                  + wind trails + atmosphere + rainfall gauge + overlays
"""
import sys, os, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import cartopy.crs as ccrs
from scipy.interpolate import RegularGridInterpolator
import config as C
import if_render as R
from if_data import get_temp, get_wind, get_rain, get_rain_field

PC = ccrs.PlateCarree()
D = C.PART_DOMAIN


def time_at(i):
    return C.T0 + (C.T1 - C.T0) * (i / (C.NFRAMES - 1))


# ---------------- particle simulation ----------------
def _wind_interp(t):
    la, lo, U, V = get_wind(t)
    fu = RegularGridInterpolator((la, lo), U, bounds_error=False, fill_value=0.0)
    fv = RegularGridInterpolator((la, lo), V, bounds_error=False, fill_value=0.0)
    return fu, fv


def _rand_pos(n):
    """Equal-area random spawn over the (global) domain: uniform lon, arcsin-uniform lat."""
    lon = np.random.uniform(D["W"], D["E"], n)
    s0, s1 = np.sin(np.radians(D["S"])), np.sin(np.radians(D["N"]))
    lat = np.degrees(np.arcsin(np.random.uniform(s0, s1, n)))
    return lon, lat


def simulate():
    os.makedirs(C.SIM_DIR, exist_ok=True)
    np.random.seed(42)
    lon, lat = _rand_pos(C.N_PART)
    age = np.random.randint(0, C.AGE_MAX, C.N_PART)
    maxage = np.random.randint(C.AGE_MIN, C.AGE_MAX, C.N_PART)
    pos = np.lib.format.open_memmap(f"{C.SIM_DIR}/pos.npy", mode="w+",
                                    dtype="f4", shape=(C.NFRAMES, C.N_PART, 2))
    ages = np.lib.format.open_memmap(f"{C.SIM_DIR}/age.npy", mode="w+",
                                     dtype="i2", shape=(C.NFRAMES, C.N_PART))
    for i in range(C.NFRAMES):
        fu, fv = _wind_interp(time_at(i))
        pts = np.column_stack([lat, lon])
        u = fu(pts); v = fv(pts)
        spd = np.hypot(u, v)
        coslat = np.cos(np.radians(lat))
        lon = lon + u * C.SPEED_K / np.clip(coslat, 0.3, 1.0)
        lat = lat + v * C.SPEED_K
        lon = (lon + 180.0) % 360.0 - 180.0          # wrap longitude around the globe
        age = age + 1
        dead = ((age > maxage) | (spd < 0.3) |
                (lat < D["S"]) | (lat > D["N"]))      # no lon bounds: it wraps
        nd = int(dead.sum())
        if nd:
            nl, na = _rand_pos(nd)
            lon[dead] = nl; lat[dead] = na
            age[dead] = 0
            maxage[dead] = np.random.randint(C.AGE_MIN, C.AGE_MAX, nd)
        pos[i, :, 0] = lon; pos[i, :, 1] = lat
        ages[i] = age
        if i % 200 == 0:
            print(f"sim {i}/{C.NFRAMES}", flush=True)
    pos.flush(); ages.flush()
    print("SIM DONE", flush=True)


# ---------------- rendering ----------------
_pos = _age = None
def _load_sim():
    global _pos, _age
    if _pos is None:
        _pos = np.load(f"{C.SIM_DIR}/pos.npy", mmap_mode="r")
        _age = np.load(f"{C.SIM_DIR}/age.npy", mmap_mode="r")
    return _pos, _age


def _trail_segments(ax, i):
    pos, age = _load_sim()
    proj = ax.projection
    k0 = max(0, i - C.HIST + 1)
    frames = list(range(k0, i + 1))
    ages_now = age[i]
    xy = {}
    for f in frames:
        ll = np.asarray(pos[f])
        p = proj.transform_points(PC, ll[:, 0], ll[:, 1])
        xy[f] = p[:, :2]
    segs, alphas = [], []
    for sk in range(1, len(frames)):
        f_prev = frames[sk - 1]
        back = i - f_prev
        valid = ages_now >= back
        a = xy[f_prev][valid]; b = xy[frames[sk]][valid]
        good = np.isfinite(a).all(1) & np.isfinite(b).all(1)
        a, b = a[good], b[good]
        if len(a) == 0:
            continue
        segs.append(np.stack([a, b], axis=1))
        alphas.append(np.full(len(a), max(1.0 - (back - 1) / C.HIST, 0.0)))
    if not segs:
        return None
    S = np.concatenate(segs, 0)
    A = np.concatenate(alphas) * 0.85
    colors = np.zeros((len(A), 4)); colors[:, :3] = 0.97; colors[:, 3] = A
    return LineCollection(S, colors=colors, linewidths=0.8, zorder=7, capstyle="round")


def render_range(a, b):
    os.makedirs(C.FRAMES_DIR, exist_ok=True)
    for i in range(a, b):
        t = time_at(i)
        cam = R.cam_at(i / (C.NFRAMES - 1))
        fig = plt.figure(figsize=(16, 9), dpi=C.DPI); fig.patch.set_facecolor("black")
        ax = R.make_ax(fig, cam)
        la, lo, T = get_temp(t); R.draw_globe(ax, la, lo, T)
        rf = get_rain_field(t)
        if rf is not None:
            rla, rlo, rain = rf; R.draw_rain_overlay(ax, rla, rlo, rain)
        R.draw_graticule(ax)
        R.draw_borders(ax)
        lc = _trail_segments(ax, i)
        if lc is not None:
            ax.add_collection(lc)
        R.draw_labels(ax)
        R.draw_atmosphere(fig)
        R.draw_rain_gauge(fig, ax, get_rain(t))
        R.draw_title(fig)
        R.draw_timestamp(fig, t)
        R.add_colorbar(fig)
        R.add_rain_colorbar(fig)
        fig.savefig(f"{C.FRAMES_DIR}/frame_{i:05d}.png", facecolor="black")
        plt.close(fig)
        if i % 50 == 0:
            print(f"render {i}", flush=True)
    print(f"DONE [{a},{b})", flush=True)


if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    if sys.argv[1] == "simulate":
        simulate()
    elif sys.argv[1] == "render":
        render_range(int(sys.argv[2]), int(sys.argv[3]))
