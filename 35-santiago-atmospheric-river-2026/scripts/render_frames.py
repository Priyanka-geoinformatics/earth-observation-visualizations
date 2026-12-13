"""Render frames [A, B) of the Santiago atmospheric-river animation.

Usage:  python render_frames.py A B
Timeline runs T0..T1; NFRAMES = (#30-min steps) * FRAMES_PER_STEP so motion is
smooth (precip is interpolated in time by sa_data.get_imerg).
"""
import sys, os, datetime as dt
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import config as C
import sa_render as R
from sa_data import get_imerg

NSTEPS = int((C.T1 - C.T0).total_seconds() // 1800)   # 30-min granules
NFRAMES = NSTEPS * C.FRAMES_PER_STEP
SPAN = (C.T1 - C.T0).total_seconds()


def frame_time(i):
    return C.T0 + dt.timedelta(seconds=SPAN * i / NFRAMES)


def render(i):
    t = frame_time(i)
    cam = R.cam_at(i / max(NFRAMES - 1, 1))
    lat, lon, rain, snow = get_imerg(t)
    fig = plt.figure(figsize=(16, 9), dpi=C.DPI)
    fig.patch.set_facecolor("black")
    ax = R.make_ax(fig, cam)
    R.draw_base(ax, t)
    R.draw_borders(ax)
    R.draw_precip(ax, lat, lon, rain, snow)
    R.draw_labels(ax)
    R.draw_atmosphere(fig)
    R.draw_title(fig)
    R.draw_timestamp(fig, t)
    R.add_colorbars(fig)
    out = f"{C.FRAMES_DIR}/frame_{i:05d}.png"
    fig.savefig(out, facecolor="black")
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(C.FRAMES_DIR, exist_ok=True)
    a = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    b = int(sys.argv[2]) if len(sys.argv) > 2 else NFRAMES
    print(f"NFRAMES={NFRAMES}  rendering [{a},{b})", flush=True)
    for i in range(a, b):
        render(i)
        if i % 20 == 0:
            print(f"  frame {i}", flush=True)
    print(f"DONE [{a},{b})", flush=True)
