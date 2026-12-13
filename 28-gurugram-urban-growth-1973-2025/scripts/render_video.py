#!/usr/bin/env python
"""Render the NASA-SVS-style false-color time-lapse video from epoch composites.

Loads data/<epoch>.npz, stretches each to a clean false-color image,
histogram-matches every epoch to a reference epoch so colour does not jump
between the MSS and modern sensors, then builds annotated frames (title bar,
big year read-out, caption, Survey-of-India locator inset, scale bar) with
cross-fades between epochs and encodes an mp4 with h264_videotoolbox.

Usage:  python render_video.py --config config.py
"""
import argparse, importlib.util, pathlib, subprocess, sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from skimage.exposure import match_histograms

MISC = pathlib.Path("/Users/priyankashukla/Documents/miscellaneous")
SOI_STATE = MISC / "India" / "91" / "STATE_BOUNDARY.shp"

FPS = 30
W = 1280                      # image/display width
TOP = 76                     # title bar height
BOT = 208                    # bottom caption/inset bar height
BG = (12, 14, 18)
FG = (236, 238, 242)
ACCENT = (255, 120, 90)


# ---------- helpers ----------
def load_config(path):
    spec = importlib.util.spec_from_file_location("cfg", path)
    cfg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cfg)
    return cfg


def font(sz, bold=False):
    cands = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    ]
    for c in cands:
        try:
            return ImageFont.truetype(c, sz)
        except Exception:
            continue
    return ImageFont.load_default()


def stretch(rgb_float, pct=(2, 98)):
    """Robust per-channel percentile stretch to 0..1, nan-filled."""
    out = np.empty_like(rgb_float, dtype="float32")
    for k in range(3):
        ch = rgb_float[..., k]
        med = np.nanmedian(ch)
        ch = np.where(np.isnan(ch), med, ch)
        lo, hi = np.nanpercentile(ch, pct)
        out[..., k] = np.clip((ch - lo) / (hi - lo + 1e-9), 0, 1)
    # mild gamma to lift midtones (urban grey vs red veg)
    return np.clip(out ** 0.9, 0, 1)


def wrap(draw, text, fnt, maxw):
    words, lines, cur = text.split(), [], ""
    for w in words:
        t = (cur + " " + w).strip()
        if draw.textlength(t, font=fnt) <= maxw:
            cur = t
        else:
            lines.append(cur); cur = w
    if cur:
        lines.append(cur)
    return lines


# ---------- locator inset (Survey of India boundary) ----------
def make_locator(center, size=300):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import geopandas as gpd
    gdf = gpd.read_file(SOI_STATE).to_crs(4326)
    fig = plt.figure(figsize=(size / 100, size / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
    gdf.boundary.plot(ax=ax, color=(0.75, 0.78, 0.82), linewidth=0.5)
    gdf.dissolve().boundary.plot(ax=ax, color=(0.92, 0.94, 0.97), linewidth=1.0)
    ax.plot(center[0], center[1], marker="o", ms=8, mfc=(1, 0.47, 0.35),
            mec="white", mew=1.2, zorder=5)
    ax.set_xlim(66, 98); ax.set_ylim(6, 37.5); ax.set_aspect("equal")
    buf = MISC / "gurugram_urban_growth" / "frames" / "_locator.png"
    buf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(buf, transparent=True, dpi=100)
    plt.close(fig)
    im = Image.open(buf).convert("RGBA")
    return im


# ---------- frame composition ----------
def compose(img01, year, cfg, inset, loc_label, scale_m_per_px):
    disp_h = round(W * img01.shape[0] / img01.shape[1])
    H = TOP + disp_h + BOT
    base = Image.new("RGB", (W, H), BG)
    pic = Image.fromarray((img01 * 255).astype("uint8")).resize((W, disp_h), Image.LANCZOS)
    base.paste(pic, (0, TOP))
    d = ImageDraw.Draw(base, "RGBA")

    # title bar
    d.text((28, TOP // 2), cfg.TITLE, font=font(34, True), fill=FG, anchor="lm")
    d.text((W - 28, TOP // 2), cfg.SUBTITLE, font=font(20), fill=(170, 176, 184), anchor="rm")

    # big year read-out, lower-left over image
    yb = TOP + disp_h
    d.rectangle([0, yb, W, H], fill=BG)
    d.text((28, yb + 30), year, font=font(72, True), fill=ACCENT, anchor="lm")
    d.text((30, yb + 74), "LANDSAT FALSE COLOR", font=font(15), fill=(150, 156, 164), anchor="lm")

    # caption (wrapped) centre-bottom, kept clear of the locator inset column
    cfnt = font(17)
    lines = wrap(d, cfg.CAPTION, cfnt, 760)
    cy = yb + 22
    for ln in lines:
        d.text((300, cy), ln, font=cfnt, fill=(205, 210, 216)); cy += 23

    # legend chips
    lx, ly = 300, cy + 6
    for col, txt in [((210, 70, 70), "irrigated vegetation"), ((150, 160, 172), "built-up / impervious")]:
        d.rectangle([lx, ly, lx + 16, ly + 16], fill=col)
        d.text((lx + 22, ly + 8), txt, font=font(14), fill=(190, 195, 201), anchor="lm")
        lx += 40 + d.textlength(txt, font=font(14))

    # scale bar on image (2 km)
    km = 2
    px = int(km * 1000 / scale_m_per_px * W / img01.shape[1])
    sx, sy = 28, TOP + disp_h - 34
    d.rectangle([sx, sy, sx + px, sy + 6], fill=(255, 255, 255, 230))
    d.text((sx, sy - 18), f"{km} km", font=font(14, True), fill=(255, 255, 255, 230))

    # locator inset bottom-right
    iw = 168
    ins = inset.resize((iw, iw))
    base.paste(ins, (W - iw - 18, H - iw - 14), ins)
    d.text((W - iw - 18 + iw // 2, H - 10), loc_label, font=font(13), fill=(200, 205, 211), anchor="mb")
    return base


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--fps", type=int, default=FPS)
    args = ap.parse_args()
    cfg = load_config(args.config)
    root = pathlib.Path(args.config).resolve().parent.parent
    data_dir, frames_dir, out_dir = root / "data", root / "frames", root / "output"
    frames_dir.mkdir(exist_ok=True); out_dir.mkdir(exist_ok=True)

    # load + stretch, histogram-match to reference
    labels = [e[0] for e in cfg.EPOCHS]
    raw = {l: np.load(data_dir / f"{l}.npz")["rgb"] for l in labels}
    strat = {l: stretch(raw[l]) for l in labels}
    ref = strat[cfg.REF_EPOCH]
    imgs = {}
    for l in labels:
        m = match_histograms(strat[l], ref, channel_axis=-1).astype("float32")
        imgs[l] = (0.7 * m + 0.3 * strat[l])      # keep some native character
    scale_m_per_px = cfg.RES * imgs[labels[0]].shape[1] / W  # metres per display px basis

    inset = make_locator(cfg.CENTER)

    # build frame list: fade between epochs then hold
    seq = []  # (imgA_label, imgB_label, alpha, year_label)
    seq += [(labels[0], labels[0], 1.0, labels[0])] * int(1.6 * args.fps)  # opening hold
    for i in range(1, len(labels)):
        a, b = labels[i - 1], labels[i]
        for f in range(int(0.9 * args.fps)):                 # cross-fade
            al = (f + 1) / int(0.9 * args.fps)
            yr = b if al > 0.5 else a
            seq.append((a, b, al, yr))
        seq += [(b, b, 1.0, b)] * int(1.1 * args.fps)        # hold
    seq += [(labels[-1], labels[-1], 1.0, labels[-1])] * int(2.0 * args.fps)  # final hold

    n = len(seq)
    for i, (a, b, al, yr) in enumerate(seq):
        img = imgs[a] if al == 1.0 else (1 - al) * imgs[a] + al * imgs[b]
        frame = compose(np.clip(img, 0, 1), yr, cfg, inset, cfg.LOCATOR_LABEL, scale_m_per_px)
        frame.save(frames_dir / f"f{i:04d}.png")
        if i % 30 == 0:
            print(f"frame {i}/{n}", flush=True)

    out = out_dir / f"{cfg.NAME.lower()}_urban_growth_{cfg.EPOCHS[0][0]}_{cfg.EPOCHS[-1][0]}.mp4"
    cmd = ["ffmpeg", "-y", "-framerate", str(args.fps), "-i", str(frames_dir / "f%04d.png"),
           "-c:v", "h264_videotoolbox", "-b:v", "10M", "-pix_fmt", "yuv420p",
           "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2", str(out)]
    subprocess.run(cmd, check=True)
    print("WROTE", out, flush=True)


if __name__ == "__main__":
    main()
