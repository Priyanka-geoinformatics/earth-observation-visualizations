"""NASA-SVS-style globe render of GEOS-CF surface ozone for ASIA-AQ 2024.

Recreates the look of SVS 4447 (KORUS-AQ surface ozone): a dim natural-colour,
hillshaded Earth on black, with surface ozone draped as a semi-transparent overlay
coloured blue (low) -> yellow (high) exactly like the reference video, crisp black
coastlines/borders, a date label bottom-left, slow camera zoom onto East/SE Asia.

Pipeline per frame:
  temporal-interp daily o3 -> cmap+alpha LUT -> upsample -> alpha-composite over the
  darkened Earth -> black outlines on top -> opaque texture on a sphere -> screenshot
  -> PIL overlay (title, date, colorbar, credit).

Run (chunked by render_all.sh):
  conda run -n melissa_viz python -I -u scripts/render_globe_o3.py --nframes 1308 --start 0 --count 150
  conda run -n melissa_viz python -I -u scripts/render_globe_o3.py --preview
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
GLAT, GLON = 22.0, 80.0           # camera centre (India centred)
CAM_D = 3.30                       # camera distance (globe radius = 1)
Z0, Z1 = 1.06, 1.80               # zoom start -> end
DRIFT = 9.0                       # total azimuth drift (deg)
CLIM = (18.0, 68.0)               # ppbv colour scale

# ---- ozone colormap: blue (low) -> cyan/green -> yellow (high), per the reference video ----
_OZ_NODES = [
    (0.00, "#0a1a40"), (0.14, "#163a86"), (0.30, "#2f66ad"), (0.46, "#4f93b0"),
    (0.58, "#8fae72"), (0.72, "#cabf3c"), (0.86, "#f2d81f"), (1.00, "#fff54a"),
]
OZ_CMAP = LinearSegmentedColormap.from_list(
    "ozone", [(p, c) for p, c in _OZ_NODES], N=256)


def _font(paths, size):
    for p in paths:
        if os.path.exists(p):
            try:
                return ImageFont.truetype(p, size)
            except Exception:
                pass
    return ImageFont.load_default()

SERIF = ["/System/Library/Fonts/Supplemental/Georgia.ttf",
         "/Library/Fonts/Georgia.ttf",
         matplotlib.get_data_path() + "/fonts/ttf/DejaVuSerif.ttf"]
SERIF_B = ["/System/Library/Fonts/Supplemental/Georgia Bold.ttf",
           matplotlib.get_data_path() + "/fonts/ttf/DejaVuSerif-Bold.ttf"]
SANS = [matplotlib.get_data_path() + "/fonts/ttf/DejaVuSans.ttf"]


def build_luts():
    xs = np.linspace(0, 1, 256)
    rgb = (OZ_CMAP(xs)[:, :3] * 255).astype("uint8")           # (256,3)
    alpha = (0.55 + 0.42 * xs)                                  # fuller sheet; high->near opaque
    return rgb, alpha.astype("float32")


def load():
    z = np.load(os.path.join(DATA, "o3_global_2024.npz"))
    o3 = z["o3"].astype("float32")          # (T,721,1440) ppbv, lat asc, lon asc
    o3 = np.nan_to_num(o3, nan=0.0)
    return o3, z["lat"], z["lon"], z["times"]


def earth_sphere(nlo=720, nla=360):
    lon = np.linspace(-180, 180, nlo)
    lat = np.linspace(-90, 90, nla)
    LO, LA = np.meshgrid(np.radians(lon), np.radians(lat))
    x = np.cos(LA) * np.cos(LO); y = np.cos(LA) * np.sin(LO); z = np.sin(LA)
    grid = pv.StructuredGrid(x, y, z)
    pts = grid.points
    plon = np.degrees(np.arctan2(pts[:, 1], pts[:, 0]))
    plat = np.degrees(np.arcsin(np.clip(pts[:, 2], -1, 1)))
    u = (plon + 180) / 360.0
    v = (plat + 90) / 180.0
    grid.active_texture_coordinates = np.c_[u, v].astype("float32")
    return grid


def smoothstep(t):
    return t * t * (3 - 2 * t)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--nframes", type=int, default=1308)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--count", type=int, default=0)
    ap.add_argument("--framedir", default=FRAMES)
    args = ap.parse_args()
    os.makedirs(args.framedir, exist_ok=True)

    o3, lat, lon, times = load()
    T = o3.shape[0]

    # textures (north-up arrays, -180..180)
    base = np.asarray(Image.open(os.path.join(DATA, "base_earth.png")).convert("RGB")).astype("float32")
    TH, TW = base.shape[:2]
    relief = np.asarray(Image.open(os.path.join(DATA, "relief.png")).convert("L")).astype("float32") / 255.0
    shade = np.clip(0.55 + 0.75 * relief, 0, 1.3)[..., None]    # emboss terrain relief
    outl = np.asarray(Image.open(os.path.join(DATA, "outlines.png")).convert("RGBA"))
    oa = (outl[:, :, 3:4].astype("float32") / 255.0)            # outline alpha (H,W,1)
    o_rgb = outl[:, :, :3].astype("float32")

    rgb_lut, a_lut = build_luts()
    lo, hi = CLIM

    # scale factor to bring o3 (721,1440) up to texture size (TH,TW)
    zf = (TH / o3.shape[1], TW / o3.shape[2])

    grid = earth_sphere()

    # static PIL overlay (title / subtitle / colorbar / credit) rendered once
    overlay = make_static_overlay(rgb_lut)

    nf = 3 if args.preview else args.nframes
    k0, k1 = args.start, (nf if args.count == 0 else min(nf, args.start + args.count))
    if args.preview:
        fts = np.array([0, (T - 1) / 2.0, T - 1])
    else:
        fts = np.linspace(0, T - 1, nf)

    clat, clon = np.radians(GLAT), np.radians(GLON)

    for k in range(k0, k1):
        ft = fts[k]
        i0 = int(np.floor(ft)); i1 = min(i0 + 1, T - 1); f = ft - i0
        field = (1 - f) * o3[i0] + f * o3[i1]                   # (721,1440) ppbv, lat asc

        # normalise -> LUT -> colour + alpha ; flip to north-up
        norm = np.clip((field - lo) / (hi - lo), 0, 1)
        idx = (norm * 255).astype("uint8")
        oz_rgb = rgb_lut[idx].astype("float32")                # (721,1440,3)
        oz_a = a_lut[idx][..., None]                           # (721,1440,1)
        oz_rgb = oz_rgb[::-1]; oz_a = oz_a[::-1]               # north-up

        # upsample to texture grid
        oz_rgb = ndzoom(oz_rgb, (zf[0], zf[1], 1), order=1)
        oz_a = ndzoom(oz_a, (zf[0], zf[1], 1), order=1)
        oz_rgb = oz_rgb[:TH, :TW]; oz_a = np.clip(oz_a[:TH, :TW], 0, 1)

        oz_rgb = np.clip(oz_rgb * shade, 0, 255)                        # emboss relief into field
        comp = base * (1 - oz_a) + oz_rgb * oz_a                        # ozone over Earth
        comp = comp * (1 - oa) + o_rgb * oa                            # black outlines on top
        tex_img = np.clip(comp, 0, 255).astype("uint8")

        tex = pv.Texture(tex_img.copy())   # north-up array maps directly (no flipud)

        p = pv.Plotter(off_screen=True, window_size=WIN)
        p.set_background("black")
        p.add_mesh(grid, texture=tex, ambient=0.75, diffuse=0.45, specular=0.0)

        tt = smoothstep(k / max(nf - 1, 1))
        zoom = Z0 + (Z1 - Z0) * tt
        drift = np.radians(-DRIFT / 2 + DRIFT * (k / max(nf - 1, 1)))
        lo_c = clon + drift
        d = np.array([np.cos(clat) * np.cos(lo_c),
                      np.cos(clat) * np.sin(lo_c), np.sin(clat)])
        p.camera.focal_point = (0, 0, 0)
        p.camera.position = tuple(d * CAM_D)
        p.camera.up = (0, 0, 1)
        p.camera.zoom(zoom)

        shot = p.screenshot(return_img=True)
        p.close()

        frame = Image.fromarray(shot).convert("RGBA")
        frame.alpha_composite(overlay)
        draw_date(frame, str(times[i0]))
        out = os.path.join(args.framedir,
                           (f"pre_{k}.png" if args.preview else f"f{k:04d}.png"))
        frame.convert("RGB").save(out)
        if args.preview or k % 25 == 0:
            print(f"frame {k+1}/{nf}  {str(times[i0])[:10]}  zoom {zoom:.2f}", flush=True)
    print("DONE", k0, "->", k1, flush=True)


def draw_date(frame, tstr):
    # tstr like '2024-02-01T06:30:00...' -> 'Feb 01, 2024'
    import datetime as dt
    d = dt.datetime.fromisoformat(tstr[:19])
    label = d.strftime("%b %d, %Y")
    draw = ImageDraw.Draw(frame)
    f = _font(SERIF, 40)
    draw.text((52, WIN[1] - 86), label, font=f, fill=(255, 255, 255, 255))


def make_static_overlay(rgb_lut):
    ov = Image.new("RGBA", WIN, (0, 0, 0, 0))
    d = ImageDraw.Draw(ov)
    ftitle = _font(SERIF_B, 38)
    fsub = _font(SERIF, 21)
    fsmall = _font(SANS, 16)
    d.text((52, 44), "Ozone Near the Ground", font=ftitle, fill=(255, 255, 255, 255))
    d.text((54, 94),
           "Airborne and Satellite Investigation of Asian Air Quality (ASIA-AQ)  ·  "
           "February–March 2024",
           font=fsub, fill=(150, 190, 220, 255))
    # colorbar bottom-right
    cbw, cbh = 360, 18
    x0 = WIN[0] - cbw - 60
    y0 = WIN[1] - 70
    bar = np.repeat(rgb_lut[np.newaxis, :, :], cbh, axis=0)        # (cbh,256,3)
    bar_im = Image.fromarray(bar.astype("uint8")).resize((cbw, cbh))
    ov.paste(bar_im, (x0, y0))
    d.rectangle([x0, y0, x0 + cbw, y0 + cbh], outline=(255, 255, 255, 200), width=1)
    d.text((x0, y0 - 26), "Surface Ozone (parts per billion)",
           font=fsmall, fill=(220, 230, 240, 255))
    for frac, val in [(0.0, int(CLIM[0])), (0.5, int((CLIM[0]+CLIM[1])/2)), (1.0, int(CLIM[1]))]:
        xx = x0 + int(frac * cbw)
        d.text((xx - 8, y0 + cbh + 4), str(val), font=fsmall, fill=(220, 230, 240, 255))
    d.text((52, WIN[1] - 40),
           "GEOS-CF Composition Forecast  ·  NASA Global Modeling and Assimilation Office",
           font=fsmall, fill=(150, 170, 190, 220))
    return ov


if __name__ == "__main__":
    main()
