#!/usr/bin/env python
"""Season animation of the Punjab rice harvest from the NISAR dual-pol stack.

Each frame is a per-date dual-pol composite:
  R = HH (co-pol, surface)    G = HV (cross-pol, canopy)   B = HV
so standing rice reads cyan-green and harvested/bare ground reads red.
A GLOBAL contrast stretch (same across all dates) keeps brightness comparable,
so the green->red harvest sweep is real signal, not per-frame normalization.
Smooth crossfades interpolate between the four 12-day acquisitions.

  python -I scripts/animate_season.py
"""
import os, subprocess, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle
from datetime import datetime

HERE = os.path.dirname(__file__)
DATA = os.path.join(HERE, "..", "data", "tile_s1.npz")
OUT  = os.path.join(HERE, "..", "figures", "nisar_punjab_rice_season.mp4")
FRAMES = os.path.join(HERE, "..", "figures", "_frames")

HOLD, TRANS, FPS = 16, 22, 24          # frames per date / per transition
GAMMA = 0.85
CH = dict(R=(5, 97), G=(5, 98), B=(5, 98))   # global percentiles, HH/HV/HV


def oe(w=2.2):
    return [pe.withStroke(linewidth=w, foreground="black")]


def gstretch(stack, lo, hi):
    """Global percentile stretch over the whole date stack -> list of 0..1."""
    v = stack[np.isfinite(stack)]
    p0, p1 = np.nanpercentile(v, [lo, hi])
    out = np.clip((stack - p0) / (p1 - p0 + 1e-9), 0, 1) ** GAMMA
    return np.where(np.isfinite(stack), out, 0.0)


def fmt(d):
    return datetime.strptime(str(d), "%Y%m%d").strftime("%-d %b %Y")


def main():
    d = np.load(DATA, allow_pickle=True)
    HH, HV = d["hh_stack"], d["hv_stack"]      # (n, ny, nx) dB
    ext = d["extent"]; dates = [str(x) for x in d["dates"]]
    n = len(dates)
    L, Rt, Bt, T = ext

    R = gstretch(HH, *CH["R"]); G = gstretch(HV, *CH["G"])
    # vegetation reads green (small blue tint), bare ground reads red
    rgb = [np.dstack([R[i], G[i], 0.4 * G[i]]) for i in range(n)]

    # build (image_index_a, image_index_b, alpha, season_pos) per frame
    frames = []
    for i in range(n):
        for _ in range(HOLD):
            frames.append((i, i, 0.0, float(i)))
        if i < n - 1:
            for k in range(1, TRANS + 1):
                a = k / (TRANS + 1)
                ease = 0.5 - 0.5 * np.cos(np.pi * a)      # smoothstep
                frames.append((i, i + 1, ease, i + ease))

    os.makedirs(FRAMES, exist_ok=True)
    for f in os.listdir(FRAMES):
        os.remove(os.path.join(FRAMES, f))

    labels = [fmt(x) for x in dates]
    for fi, (ia, ib, a, pos) in enumerate(frames):
        img = (1 - a) * rgb[ia] + a * rgb[ib]
        cur = ib if a >= 0.5 else ia                       # nearest real date

        fig = plt.figure(figsize=(8.2, 9.0), facecolor="#0c1118")
        ax = fig.add_axes([0.06, 0.135, 0.88, 0.70])
        ax.imshow(np.clip(img, 0, 1), extent=[L, Rt, Bt, T], origin="upper",
                  interpolation="nearest")
        ax.set_xlim(L, Rt); ax.set_ylim(Bt, T); ax.axis("off")

        # scale bar
        bx = L + (Rt - L) * 0.06; by = Bt + (T - Bt) * 0.05
        ax.add_patch(Rectangle((bx, by), 2000, (T - Bt) * 0.006,
                     color="white", ec="black", lw=0.5, zorder=5))
        ax.text(bx + 1000, by + (T - Bt) * 0.02, "2 km", color="white",
                ha="center", fontsize=9, fontweight="bold", path_effects=oe(), zorder=6)
        # north arrow
        nx = Rt - (Rt - L) * 0.05; ny = Bt + (T - Bt) * 0.06
        ax.annotate("N", xy=(nx, ny + (T - Bt) * 0.055), xytext=(nx, ny),
                    ha="center", va="center", color="white", fontsize=11,
                    fontweight="bold", path_effects=oe(), zorder=6,
                    arrowprops=dict(arrowstyle="-|>", color="white", lw=1.8))

        # titles
        fig.text(0.06, 0.955, "Punjab's rice-to-wheat turnover, by radar",
                 fontsize=16, fontweight="bold", color="white")
        fig.text(0.06, 0.920,
                 "NASA–ISRO Synthetic Aperture Radar · L-band dual-pol "
                 "· Faridkot–Moga, Punjab", fontsize=9.5, color="#9fb0c8")
        fig.text(0.06, 0.896, "Late kharif rice  →  early rabi wheat "
                 "(12-day repeat)", fontsize=9, color="#7f8ea8", style="italic")
        # big current date
        fig.text(0.94, 0.918, labels[cur], fontsize=15, fontweight="bold",
                 color="#ffe08a", ha="right")

        # timeline with the 4 acquisition ticks + moving dot
        tax = fig.add_axes([0.06, 0.065, 0.88, 0.03]); tax.axis("off")
        tax.set_xlim(0, 1); tax.set_ylim(0, 1)
        tax.plot([0.02, 0.98], [0.5, 0.5], color="#44506a", lw=2, zorder=1)
        for j in range(n):
            xj = 0.02 + 0.96 * (j / (n - 1))
            tax.plot(xj, 0.5, "o", ms=7, mfc="#2a3448", mec="#7a8aa6",
                     mew=1, zorder=2)
            tax.text(xj, -0.55, labels[j].replace(" 2026", ""), ha="center",
                     va="top", fontsize=7.5, color="#9fb0c8")
        xd = 0.02 + 0.96 * (pos / (n - 1))
        tax.plot(xd, 0.5, "o", ms=11, mfc="#ffe08a", mec="white", mew=1.2, zorder=3)

        # compact legend
        leg = [("#2ecc71", "vegetation / crop (cross-pol HV)"),
               ("#e23b2e", "bare / open ground (co-pol HH)")]
        lx = 0.06
        for col, txt in leg:
            fig.patches.append(plt.Rectangle((lx, 0.018), 0.016, 0.016,
                               transform=fig.transFigure, color=col))
            fig.text(lx + 0.022, 0.026, txt, fontsize=8, color="#c7d2e3", va="center")
            lx += 0.30
        fig.text(0.94, 0.026, "GCOV · ASF DAAC / NASA Earthdata",
                 fontsize=7, color="#6b7890", ha="right")

        fig.savefig(os.path.join(FRAMES, f"f{fi:04d}.png"), dpi=130,
                    facecolor="#0c1118")
        plt.close(fig)
    print(f"wrote {len(frames)} frames")

    # encode (Apple VideoToolbox h264; mpeg4 fallback)
    inp = os.path.join(FRAMES, "f%04d.png")
    base = ["ffmpeg", "-y", "-framerate", str(FPS), "-i", inp,
            "-pix_fmt", "yuv420p", "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2"]
    for codec in (["-c:v", "h264_videotoolbox", "-b:v", "6M"],
                  ["-c:v", "mpeg4", "-q:v", "3"]):
        r = subprocess.run(base + codec + [OUT], capture_output=True, text=True)
        if r.returncode == 0:
            print("encoded ->", os.path.abspath(OUT), "codec", codec[1]); return
        print("codec", codec[1], "failed:", r.stderr.splitlines()[-1] if r.stderr else "")
    raise SystemExit("ffmpeg failed")


if __name__ == "__main__":
    main()
