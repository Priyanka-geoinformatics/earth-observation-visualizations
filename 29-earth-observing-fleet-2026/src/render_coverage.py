#!/usr/bin/env python3
"""NASA Earth Observing Fleet 2026 -- DAILY COVERAGE visualization.

Each satellite paints its instrument swath onto the globe as it flies, in its OWN
colour. Painting is incremental & last-painter: every orbit a satellite repaints
its track (with a glowing fresh sweep that fades to a faint persistent tint), so
ALL satellites stay visible even where they share a ground track (e.g. the A-Train
birds flying the same path minutes apart). A live "% of Earth observed" counter
grows with cumulative coverage.

Earth-fixed (ITRS) frame; camera orbits to reveal all longitudes. Coverage is a
translucent RGBA shell just above the surface (per-vertex RGBA updated per frame).

Usage:
  python src/render_coverage.py --test 6     # spread test frames
  python src/render_coverage.py              # full render
Reuses data/fleet_tles.txt from download_tles.py.
"""
import argparse
import os

import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT, "data")
FRAMES_DIR = os.path.join(ROOT, "frames_cov")
os.makedirs(FRAMES_DIR, exist_ok=True)

# ------------------------------------------------------------------ CONFIG ----
CONFIG = dict(
    start_utc=(2026, 12, 1, 0, 0, 0),
    duration_hours=6.0,
    fps=30,
    video_seconds=50,
    width=1920, height=1080,
    earth_radius_km=6371.0,
    paint_dt_s=6.0,              # fine sub-point sampling -> continuous swaths
    grid_nlon=1024, grid_nlat=512,
    glow_frames=34,             # frames a fresh swath glows before settling
    camera_distance_factor=3.5,
    camera_view_angle=38.0,
    camera_elev_deg=16.0,
    camera_spin_deg=300.0,
    earth_texture="/Users/priyankashukla/Documents/miscellaneous/amazon-fires-2024/data/base_earth.png",
    star_texture="/Users/priyankashukla/Library/Caches/pyvista_3/planet3d-matlab/stars.jpg",
    fresh_alpha=235,            # alpha of a just-painted cell
    settle_alpha=55,            # alpha of a long-ago-scanned cell (persists)
    white_mix=0.6,             # how much a fresh sweep brightens toward white
    dot_color=(235, 245, 255),
    label_color=(170, 200, 235),
    title="NASA Earth-Observing Fleet — Six Hours of Coverage",
)

# instrument swath widths (km). 0 => non-imaging (dot only, e.g. gravimetry).
SWATH_KM = {
    "Terra": 2330, "Aqua": 2330, "Aura": 2600, "Suomi NPP": 3060,
    "Landsat 8": 185, "Landsat 9": 185, "SMAP": 1000, "GPM Core": 885,
    "OCO-2": 50, "ICESat-2": 50, "GRACE-FO 1": 0, "GRACE-FO 2": 0,
    "Jason-3": 60, "SWOT": 120, "PACE": 2660, "NISAR": 242,
}

# per-satellite swath colours (fleet order = download/TLE order)
SAT_PALETTE = [
    (255, 110, 80),   # Terra      orange-red
    (90, 220, 255),   # Aqua       cyan
    (190, 130, 255),  # Aura       violet
    (120, 230, 140),  # Suomi NPP  green
    (255, 225, 90),   # Landsat 8  yellow
    (255, 175, 70),   # Landsat 9  gold
    (255, 110, 200),  # SMAP       magenta
    (80, 230, 200),   # GPM Core   teal
    (190, 240, 90),   # OCO-2      lime
    (120, 180, 255),  # ICESat-2   sky blue
    (200, 200, 210),  # GRACE-FO 1 grey (no swath)
    (170, 175, 190),  # GRACE-FO 2 grey (no swath)
    (255, 160, 90),   # Jason-3    orange
    (255, 150, 170),  # SWOT       pink
    (100, 240, 180),  # PACE       aqua-green
    (205, 120, 230),  # NISAR      purple
]

FONTS = ["/System/Library/Fonts/Supplemental/Arial.ttf",
         "/System/Library/Fonts/HelveticaNeue.ttc", "/Library/Fonts/Arial.ttf"]


def load_font(sz):
    for p in FONTS:
        if os.path.exists(p):
            try:
                return ImageFont.truetype(p, sz)
            except Exception:
                pass
    return ImageFont.load_default()


# -------------------------------------------------------------- satellites ----
def build_satellites():
    from skyfield.api import load, EarthSatellite
    ts = load.timescale()
    with open(os.path.join(DATA_DIR, "fleet_tles.txt")) as f:
        lines = [ln.rstrip() for ln in f if ln.strip()]
    sats, names = [], []
    for i in range(0, len(lines) - 2, 3):
        sats.append(EarthSatellite(lines[i + 1], lines[i + 2], lines[i], ts))
        names.append(lines[i])
    return ts, sats, names


# -------------------------------------------------------------- geometry ------
def make_sphere_grid(radius, nlon, nlat):
    lon = np.linspace(-180, 180, nlon)
    lat = np.linspace(90, -90, nlat)
    LON, LAT = np.meshgrid(np.radians(lon), np.radians(lat))
    x = radius * np.cos(LAT) * np.cos(LON)
    y = radius * np.cos(LAT) * np.sin(LON)
    z = radius * np.sin(LAT)
    return pv.StructuredGrid(x, y, z), lon, lat


def make_earth_mesh(radius):
    grid, lon, lat = make_sphere_grid(radius, 720, 360)
    LON, LAT = np.meshgrid(lon, lat)
    u = (LON + 180) / 360.0
    v = (90 - LAT) / 180.0
    grid.active_texture_coordinates = np.c_[u.ravel(order="F"), v.ravel(order="F")]
    return grid


def make_star_sphere(radius):
    sph = pv.Sphere(radius=radius, theta_resolution=120, phi_resolution=120)
    p = sph.points
    r = np.linalg.norm(p, axis=1)
    la = np.degrees(np.arcsin(np.clip(p[:, 2] / r, -1, 1)))
    lo = np.degrees(np.arctan2(p[:, 1], p[:, 0]))
    sph.active_texture_coordinates = np.c_[(lo + 180) / 360.0, (90 - la) / 180.0]
    return sph


# -------------------------------------------------------------- painting ------
def fill_cap(age, sat, la, lo, cap, si, glat, glon):
    """Paint a spherical cap (angular radius `cap` deg) centred at (la,lo): set
    age=0 and sat=si for covered cells. Windowed for speed."""
    nlat = glat.size
    cpad = cap + (glat[0] - glat[1])
    r0 = max(0, int(np.searchsorted(-glat, -(la + cpad))) - 1)
    r1 = min(nlat, int(np.searchsorted(-glat, -(la - cpad))) + 1)
    if r1 <= r0:
        return
    dlon = cap / max(np.cos(np.radians(la)), 0.12) + 0.6
    d = (glon - lo + 180) % 360 - 180
    cidx = np.where(np.abs(d) <= dlon)[0]
    if cidx.size == 0:
        return
    latw = np.radians(glat[r0:r1])[:, None]
    dd = np.radians(d[cidx])[None, :]
    gc = np.degrees(np.arccos(np.clip(
        np.sin(np.radians(la)) * np.sin(latw) +
        np.cos(np.radians(la)) * np.cos(latw) * np.cos(dd), -1, 1)))
    hit = gc <= cap
    if not hit.any():
        return
    rows = np.arange(r0, r1)
    ba = age[r0:r1][:, cidx]; ba[hit] = 0.0; age[np.ix_(rows, cidx)] = ba
    bs = sat[r0:r1][:, cidx]; bs[hit] = si; sat[np.ix_(rows, cidx)] = bs


def coverage_rgba(sat, age, cfg, colors):
    """Per-vertex RGBA (Fortran order). Fresh cells bright toward white at high
    alpha, fading over glow_frames to the satellite colour at settle_alpha."""
    nlat, nlon = sat.shape
    seen = sat >= 0
    t = np.clip(age / cfg["glow_frames"], 0, 1)[..., None]
    base = colors[np.where(seen, sat, 0)]
    col = base + (255.0 - base) * (1 - t) * cfg["white_mix"]
    alpha = cfg["fresh_alpha"] * (1 - t[..., 0]) + cfg["settle_alpha"] * t[..., 0]
    rgba = np.zeros((nlat, nlon, 4), np.uint8)
    rgba[..., :3] = np.clip(col, 0, 255).astype(np.uint8)
    rgba[..., 3] = np.where(seen, alpha, 0).astype(np.uint8)
    out = np.empty((nlat * nlon, 4), np.uint8)
    for c in range(4):
        out[:, c] = rgba[..., c].ravel(order="F")
    return out


# -------------------------------------------------------------- render --------
def render(cfg, test_frames=None):
    from skyfield.api import wgs84
    from skyfield.framelib import itrs
    ts, sats, names = build_satellites()
    n_frames = cfg["fps"] * cfg["video_seconds"]
    R = cfg["earth_radius_km"]
    dur = cfg["duration_hours"] * 3600
    t0 = cfg["start_utc"]
    colors = np.array(SAT_PALETTE[:len(sats)], float)
    name2color = {nm: SAT_PALETTE[i] for i, nm in enumerate(names)}
    dot_rgba = np.array([[*SAT_PALETTE[i], 255] for i in range(len(sats))], np.uint8)

    # fine sub-points for each satellite, grouped by the video frame they fall in
    npf = int(dur / cfg["paint_dt_s"]) + 1
    psecs = np.arange(npf) * cfg["paint_dt_s"]
    PT = ts.utc(t0[0], t0[1], t0[2], t0[3], t0[4], t0[5] + psecs)
    pframe = np.minimum(n_frames - 1, (psecs / dur * n_frames).astype(int))
    frame_samples = [[] for _ in range(n_frames)]
    print(f"Sub-points: {len(sats)} sats x {npf} samples...", flush=True)
    SLAT, SLON = [], []
    for s in sats:
        sp = wgs84.subpoint(s.at(PT))
        SLAT.append(sp.latitude.degrees)
        SLON.append(sp.longitude.degrees)
    for k in range(npf):
        f = pframe[k]
        for si in range(len(sats)):
            frame_samples[f].append((si, k))

    # dot positions (ITRS) at frame times
    fsecs = np.linspace(0, dur, n_frames)
    FT = ts.utc(t0[0], t0[1], t0[2], t0[3], t0[4], t0[5] + fsecs)
    dots = np.empty((len(sats), n_frames, 3))
    for i, s in enumerate(sats):
        dots[i] = s.at(FT).frame_xyz(itrs).km.T

    # grids
    nlon, nlat = cfg["grid_nlon"], cfg["grid_nlat"]
    glon = np.linspace(-180, 180, nlon)
    glat = np.linspace(90, -90, nlat)
    weights = np.repeat(np.cos(np.radians(glat))[:, None], nlon, axis=1)
    total_w = weights.sum()
    age = np.full((nlat, nlon), 1e9, np.float32)
    sat = np.full((nlat, nlon), -1, np.int16)
    cap = {nm: np.degrees((w / 2.0) / R) for nm, w in SWATH_KM.items()}

    # scene
    pv.global_theme.allow_empty_mesh = True
    p = pv.Plotter(off_screen=True, window_size=(cfg["width"], cfg["height"]))
    p.set_background("black")
    p.add_mesh(make_star_sphere(R * 90), texture=pv.read_texture(cfg["star_texture"]),
               lighting=False, name="stars")
    p.add_mesh(make_earth_mesh(R), texture=pv.read_texture(cfg["earth_texture"]),
               smooth_shading=True, ambient=0.22, diffuse=0.9, specular=0.0, name="earth")
    covmesh, _, _ = make_sphere_grid(R * 1.0015, nlon, nlat)
    covmesh.point_data["RGBA"] = coverage_rgba(sat, age, cfg, colors)
    p.add_mesh(covmesh, scalars="RGBA", rgba=True, lighting=False,
               name="cov", show_scalar_bar=False)
    p.remove_all_lights()
    sun = pv.Light(position=(2, 1, 0.5), focal_point=(0, 0, 0),
                   light_type="scene light"); sun.positional = False; sun.intensity = 0.55
    p.add_light(sun)
    p.add_light(pv.Light(light_type="camera light", intensity=0.38))

    cam_r = cfg["camera_distance_factor"] * R
    ft, fc, fl = load_font(34), load_font(44), load_font(20)
    want = set(range(n_frames)) if not test_frames else \
        set(np.linspace(0, n_frames - 1, test_frames).astype(int).tolist())
    last_f = max(want)
    dot_actor = None
    for f in range(last_f + 1):
        age += 1.0
        for si, k in frame_samples[f]:
            nm = names[si]
            if SWATH_KM.get(nm, 0) <= 0:
                continue
            fill_cap(age, sat, SLAT[si][k], SLON[si][k], cap[nm], si, glat, glon)
        if f not in want:
            continue
        frac = weights[sat >= 0].sum() / total_w

        az = np.radians(-50 + cfg["camera_spin_deg"] * f / max(1, n_frames - 1))
        el = np.radians(cfg["camera_elev_deg"])
        cam = np.array([cam_r * np.cos(el) * np.cos(az),
                        cam_r * np.cos(el) * np.sin(az), cam_r * np.sin(el)])
        p.camera.position = cam.tolist()
        p.camera.focal_point = (0, 0, 0)
        p.camera.up = (0, 0, 1)
        p.camera.view_angle = cfg["camera_view_angle"]

        covmesh.point_data["RGBA"] = coverage_rgba(sat, age, cfg, colors)
        dpts = dots[:, f, :]
        if dot_actor is not None:
            p.remove_actor(dot_actor, render=False)
        dcloud = pv.PolyData(dpts); dcloud.point_data["RGBA"] = dot_rgba
        dot_actor = p.add_mesh(dcloud, scalars="RGBA", rgba=True,
                               render_points_as_spheres=True, point_size=12,
                               lighting=False, name="dots", show_scalar_bar=False)

        img = Image.fromarray(p.screenshot(return_img=True))
        draw_overlay(img, p, cam, dpts, names, R, frac, cfg, ft, fc, fl, name2color)
        img.save(os.path.join(FRAMES_DIR, f"c_{f:04d}.png"))
        if f % 50 == 0 or test_frames:
            print(f"  frame {f:4d}  coverage {frac*100:4.1f}%", flush=True)
    p.close()
    print("done.", flush=True)


# -------------------------------------------------------------- overlay -------
def occluded(cam, pt, radius):
    cam = np.asarray(cam, float); pt = np.asarray(pt, float)
    d = pt - cam; L = np.linalg.norm(d); d /= L
    tca = -np.dot(cam, d)
    if tca <= 0 or tca >= L:
        return False
    return (np.dot(cam, cam) - tca * tca) < radius * radius * 0.998


def world_to_display(p, pt):
    import vtk
    c = vtk.vtkCoordinate(); c.SetCoordinateSystemToWorld()
    c.SetValue(float(pt[0]), float(pt[1]), float(pt[2]))
    return c.GetComputedDoubleDisplayValue(p.renderer)


def draw_overlay(img, p, cam, dpts, names, R, frac, cfg, ft, fc, fl, name2color):
    d = ImageDraw.Draw(img, "RGBA")
    W, H = img.width, img.height
    lc = cfg["label_color"]
    d.text((48, 40), cfg["title"], font=ft, fill=(235, 245, 255, 255))
    d.text((48, 92), "Earth observed", font=fl, fill=lc + (255,))
    d.text((48, 116), f"{frac*100:.0f}%", font=fc, fill=(185, 255, 245, 255))
    cx, cy = W / 2, H / 2
    th = fl.getbbox("Ag")[3] - fl.getbbox("Ag")[1]
    cand = []
    for pt, nm in zip(dpts, names):
        if occluded(cam, pt, R):
            continue
        dx, dy = world_to_display(p, pt)
        if not np.isfinite(dx):
            continue
        px, py = dx, H - dy
        if -40 <= px < W + 40 and -40 <= py < H + 40:
            cand.append([px, py, nm])
    for side in (-1, 1):
        g = sorted([c for c in cand if (c[0] - cx) * side >= 0], key=lambda c: c[1])
        last = None
        for px, py, nm in g:
            ang = np.arctan2(py - cy, px - cx)
            lx, ly = px + 26 * np.cos(ang), py + 26 * np.sin(ang)
            if last is not None and ly < last + th + 6:
                ly = last + th + 6
            last = ly
            sc = tuple(name2color.get(nm, lc))
            d.line([(px, py), (lx, ly)], fill=sc + (190,), width=1)
            tw = d.textbbox((0, 0), nm, font=fl)[2]
            tx = lx + 5 if side >= 0 else lx - tw - 5
            d.text((tx + 1, ly - th / 2 + 1), nm, font=fl, fill=(0, 0, 0, 170))
            d.text((tx, ly - th / 2), nm, font=fl, fill=sc + (255,))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", type=int, default=0)
    args = ap.parse_args()
    render(CONFIG, test_frames=(args.test or None))
