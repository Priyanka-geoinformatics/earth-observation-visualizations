"""Side-by-side split variant (after the NASA-AMS reference): two animated globes,
onset (15-19 June) vs peak (23-27 June), reusing the existing particle sim + data.

  render A B  -> split frames [A,B) -> frames/split/
"""
import sys, os, datetime as dt
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import config as C
import eh_render as R
import eh_anim
from eh_data import get_temp

SPLIT_DIR = C.PROJ + "/frames/split"

# fewer labels on the smaller split globes (avoid the Amsterdam/Berlin clash)
SPLIT_CITIES = {k: C.CITIES[k] for k in ("London", "Paris", "Madrid", "Rome")}

# fixed camera for both panels
CAM = dict(lon=6.0, lat=48.0, height=5.0e6)
LEFT_RECT = (0.005, 0.075, 0.49, 0.80)
RIGHT_RECT = (0.505, 0.075, 0.49, 0.80)

# sim-frame windows into the existing full sim (June 15 = frame 0 ... July 2 = frame 2040)
LW = (0, 480)       # 15 -> 19 June  (onset / cooler)
RW = (960, 1440)    # 23 -> 27 June  (peak heat)
NSPLIT = 1500       # 50 s @ 30 fps


def _idx(window, frac):
    return int(round(window[0] + frac * (window[1] - window[0])))


def _panel(fig, rect, i, header):
    ax = R.make_ax(fig, CAM, rect)
    R.draw_base(ax)
    t = eh_anim.time_at(i)
    la, lo, T = get_temp(t); R.draw_temp(ax, la, lo, T)
    R.draw_graticule(ax); R.draw_borders(ax)
    lc = eh_anim._trail_segments(ax, i)
    if lc is not None:
        ax.add_collection(lc)
    R.draw_labels(ax, SPLIT_CITIES)
    # panel header + clock, centred over the panel
    cx = rect[0] + rect[2] / 2.0
    fig.text(cx, 0.90, header, ha="center", color="white", fontsize=21,
             family="DejaVu Sans", weight="bold", path_effects=R._halo(3))
    fig.text(cx, 0.063, t.strftime("%B %d  %H:%M UTC"), ha="center", color="#e6e0cf",
             fontsize=13, family="DejaVu Sans", path_effects=R._halo())
    return t


def _colorbar(fig):
    cax = fig.add_axes([0.37, 0.042, 0.26, 0.016]); cax.set_zorder(30)
    sm = plt.cm.ScalarMappable(cmap=R._TEMP, norm=mcolors.Normalize(C.TEMP_MIN, C.TEMP_MAX))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", extend="both")
    cb.set_label("2-meter air temperature (degrees Celsius)   —   white streaks: 10-meter winds",
                 color="white", fontsize=10.5, labelpad=4)
    cb.ax.tick_params(colors="white", labelsize=8.5)
    cb.outline.set_edgecolor("#9fb0c0"); cb.outline.set_linewidth(0.6)


def render_range(a, b):
    os.makedirs(SPLIT_DIR, exist_ok=True)
    for k in range(a, b):
        frac = k / (NSPLIT - 1)
        fig = plt.figure(figsize=(16, 9), dpi=C.DPI); fig.patch.set_facecolor("black")
        _panel(fig, LEFT_RECT, _idx(LW, frac), "Onset")
        _panel(fig, RIGHT_RECT, _idx(RW, frac), "Peak")
        R.draw_atmosphere(fig, LEFT_RECT)
        R.draw_atmosphere(fig, RIGHT_RECT)
        fig.text(0.5, 0.955, "Europe's Record June Heatwave  —  onset vs. peak",
                 ha="center", color="white", fontsize=23, family="DejaVu Sans",
                 weight="bold", path_effects=R._halo(3))
        _colorbar(fig)
        fig.savefig(f"{SPLIT_DIR}/frame_{k:05d}.png", facecolor="black")
        plt.close(fig)
        if k % 50 == 0:
            print(f"split {k}", flush=True)
    print(f"DONE [{a},{b})", flush=True)


if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    render_range(int(sys.argv[1]), int(sys.argv[2]))
