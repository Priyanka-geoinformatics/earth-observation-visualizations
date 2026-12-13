"""NASA-SVS-style globe render of GEOS-CF surface PM2.5 for ASIA-AQ 2024, India-centred.

Same pipeline as the ozone piece (texture-composite globe, relief-embossed overlay,
PIL labels) but for fine particulate matter: a haze palette (pale -> orange -> red ->
purple), India-centred camera, Survey of India boundary in the outlines.

Run (chunked by render_all.sh):
  conda run -n melissa_viz python -I -u scripts/render_globe_pm25.py --nframes 1308 --start 0 --count 120
  conda run -n melissa_viz python -I -u scripts/render_globe_pm25.py --preview
"""
import os, argparse
import numpy as np
import pyvista as pv
pv.OFF_SCREEN = True
from scipy.ndimage import zoom as ndzoom
from PIL import Image, ImageDraw, ImageFont
import matplotlib
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
FRAMES = os.path.join(HERE, "frames")

WIN = (1920, 1080)
GLAT, GLON = 22.0, 80.0            # India centred
CAM_D = 3.30
Z0, Z1 = 1.06, 1.80
DRIFT = 9.0
CLIM = (5.0, 170.0)               # micrograms per cubic metre
BASE_DIM = 0.72                   # dim the Earth backdrop so haze plumes pop

# ---- PM2.5 haze palette: faint -> pale yellow -> orange -> red -> purple ----
_PM_NODES = [
    (0.00, "#20303f"), (0.14, "#b7b08b"), (0.30, "#ecdd8c"), (0.46, "#f3ad45"),
    (0.62, "#e9622c"), (0.78, "#c41f3d"), (1.00, "#7c1f6e"),
]
PM_CMAP = LinearSegmentedColormap.from_list("pm25", [(p, c) for p, c in _PM_NODES], N=256)


def _font(paths, size):
    for p in paths:
        if os.path.exists(p):
            try:
                return ImageFont.truetype(p, size)
            except Exception:
                pass
    return ImageFont.load_default()

SERIF = ["/System/Library/Fonts/Supplemental/Georgia.ttf",
         matplotlib.get_data_path() + "/fonts/ttf/DejaVuSerif.ttf"]
SERIF_B = ["/System/Library/Fonts/Supplemental/Georgia Bold.ttf",
           matplotlib.get_data_path() + "/fonts/ttf/DejaVuSerif-Bold.ttf"]
SANS = [matplotlib.get_data_path() + "/fonts/ttf/DejaVuSans.ttf"]


def build_luts():
    xs = np.linspace(0, 1, 256)
    rgb = (PM_CMAP(xs)[:, :3] * 255).astype("uint8")
    alpha = np.clip(xs ** 0.72 * 0.97, 0, 0.97)        # clean air transparent, haze opaque
    return rgb, alpha.astype("float32")


def load():
    z = np.load(os.path.join(DATA, "pm25_global_2024.npz"))
    f = np.nan_to_num(z["pm25"].astype("float32"), nan=0.0)   # (T,721,1440) ug/m3
    return f, z["lat"], z["lon"], z["times"]


def earth_sphere(nlo=720, nla=360):
    lon = np.linspace(-180, 180, nlo); lat = np.linspace(-90, 90, nla)
    LO, LA = np.meshgrid(np.radians(lon), np.radians(lat))
    x = np.cos(LA) * np.cos(LO); y = np.cos(LA) * np.sin(LO); z = np.sin(LA)
    grid = pv.StructuredGrid(x, y, z)
    pts = grid.points
    plon = np.degrees(np.arctan2(pts[:, 1], pts[:, 0]))
    plat = np.degrees(np.arcsin(np.clip(pts[:, 2], -1, 1)))
    grid.active_texture_coordinates = np.c_[(plon + 180) / 360, (plat + 90) / 180].astype("float32")
    return grid


def smoothstep(t):
    return t * t * (3 - 2 * t)


def _text(d, xy, s, font, fill):
    """Draw text with a soft dark shadow for legibility over bright haze."""
    x, y = xy
    for dx, dy in ((2, 2), (1, 1)):
        d.text((x + dx, y + dy), s, font=font, fill=(0, 0, 0, 150))
    d.text((x, y), s, font=font, fill=fill)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--nframes", type=int, default=1308)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--count", type=int, default=0)
    ap.add_argument("--framedir", default=FRAMES)
    args = ap.parse_args()
    os.makedirs(args.framedir, exist_ok=True)

    fld, lat, lon, times = load()
    T = fld.shape[0]

    base = np.asarray(Image.open(os.path.join(DATA, "base_earth.png")).convert("RGB")).astype("float32") * BASE_DIM
    TH, TW = base.shape[:2]
    relief = np.asarray(Image.open(os.path.join(DATA, "relief.png")).convert("L")).astype("float32") / 255.0
    shade = np.clip(0.55 + 0.75 * relief, 0, 1.3)[..., None]
    outl = np.asarray(Image.open(os.path.join(DATA, "outlines.png")).convert("RGBA"))
    oa = outl[:, :, 3:4].astype("float32") / 255.0
    o_rgb = outl[:, :, :3].astype("float32")

    rgb_lut, a_lut = build_luts()
    lo, hi = CLIM
    zf = (TH / fld.shape[1], TW / fld.shape[2])
    grid = earth_sphere()
    overlay = make_static_overlay(rgb_lut)

    nf = 3 if args.preview else args.nframes
    k0, k1 = args.start, (nf if args.count == 0 else min(nf, args.start + args.count))
    fts = np.array([0, (T - 1) / 2.0, T - 1]) if args.preview else np.linspace(0, T - 1, nf)
    clat, clon = np.radians(GLAT), np.radians(GLON)

    for k in range(k0, k1):
        ft = fts[k]
        i0 = int(np.floor(ft)); i1 = min(i0 + 1, T - 1); f = ft - i0
        field = (1 - f) * fld[i0] + f * fld[i1]

        norm = np.clip((field - lo) / (hi - lo), 0, 1)
        idx = (norm * 255).astype("uint8")
        oz_rgb = rgb_lut[idx].astype("float32")
        oz_a = a_lut[idx][..., None]
        oz_rgb = oz_rgb[::-1]; oz_a = oz_a[::-1]
        oz_rgb = ndzoom(oz_rgb, (zf[0], zf[1], 1), order=1)[:TH, :TW]
        oz_a = np.clip(ndzoom(oz_a, (zf[0], zf[1], 1), order=1)[:TH, :TW], 0, 1)

        oz_rgb = np.clip(oz_rgb * shade, 0, 255)
        comp = base * (1 - oz_a) + oz_rgb * oz_a
        comp = comp * (1 - oa) + o_rgb * oa
        tex = pv.Texture(np.clip(comp, 0, 255).astype("uint8").copy())

        p = pv.Plotter(off_screen=True, window_size=WIN)
        p.set_background("black")
        p.add_mesh(grid, texture=tex, ambient=0.75, diffuse=0.45, specular=0.0)
        tt = smoothstep(k / max(nf - 1, 1))
        zoom = Z0 + (Z1 - Z0) * tt
        drift = np.radians(-DRIFT / 2 + DRIFT * (k / max(nf - 1, 1)))
        lo_c = clon + drift
        d = np.array([np.cos(clat) * np.cos(lo_c), np.cos(clat) * np.sin(lo_c), np.sin(clat)])
        p.camera.focal_point = (0, 0, 0); p.camera.position = tuple(d * CAM_D)
        p.camera.up = (0, 0, 1); p.camera.zoom(zoom)
        shot = p.screenshot(return_img=True); p.close()

        frame = Image.fromarray(shot).convert("RGBA")
        frame.alpha_composite(overlay)
        draw_date(frame, str(times[i0]))
        out = os.path.join(args.framedir, (f"pre_{k}.png" if args.preview else f"f{k:04d}.png"))
        frame.convert("RGB").save(out)
        if args.preview or k % 25 == 0:
            print(f"frame {k+1}/{nf}  {str(times[i0])[:10]}  zoom {zoom:.2f}", flush=True)
    print("DONE", k0, "->", k1, flush=True)


def draw_date(frame, tstr):
    import datetime as dt
    d = dt.datetime.fromisoformat(tstr[:19])
    _text(ImageDraw.Draw(frame), (52, WIN[1] - 86), d.strftime("%b %d, %Y"),
          _font(SERIF, 40), (255, 255, 255, 255))


def make_static_overlay(rgb_lut):
    ov = Image.new("RGBA", WIN, (0, 0, 0, 0)); d = ImageDraw.Draw(ov)
    _text(d, (52, 44), "Fine Particulate Matter Near the Ground",
          _font(SERIF_B, 38), (255, 255, 255, 255))
    _text(d, (54, 94),
          "Airborne and Satellite Investigation of Asian Air Quality (ASIA-AQ)  ·  "
          "February–March 2024",
          _font(SERIF, 21), (170, 205, 230, 255))
    fsmall = _font(SANS, 16)
    cbw, cbh = 360, 18
    x0 = WIN[0] - cbw - 60; y0 = WIN[1] - 70
    bar = np.repeat(rgb_lut[np.newaxis, :, :], cbh, axis=0)
    ov.paste(Image.fromarray(bar.astype("uint8")).resize((cbw, cbh)), (x0, y0))
    d.rectangle([x0, y0, x0 + cbw, y0 + cbh], outline=(255, 255, 255, 200), width=1)
    _text(d, (x0, y0 - 26), "Concentration (micrograms per cubic metre)",
          fsmall, (225, 232, 240, 255))
    for frac, val in [(0.0, int(CLIM[0])), (0.5, int((CLIM[0]+CLIM[1])/2)), (1.0, int(CLIM[1]))]:
        xx = x0 + int(frac * cbw)
        _text(d, (xx - 8, y0 + cbh + 4), str(val) + ("+" if frac == 1.0 else ""),
              fsmall, (225, 232, 240, 255))
    _text(d, (52, WIN[1] - 40),
          "GEOS-CF Composition Forecast  ·  NASA Global Modeling and Assimilation Office",
          fsmall, (170, 190, 205, 230))
    return ov


if __name__ == "__main__":
    main()
