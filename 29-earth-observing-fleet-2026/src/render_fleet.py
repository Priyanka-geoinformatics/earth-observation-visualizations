#!/usr/bin/env python3
"""NASA Earth Observing Fleet 2026 -- orbital visualization (SVS #4070 recreation).

Inertial (GCRS) frame, matching the original look: orbit rings roughly fixed in
space while the Blue Marble rotates inside them, fixed starfield, cyan tracks,
glowing satellite dots, screen-projected leader-line labels, sun-direction
terminator shading.

Pipeline:
  download_tles.py  -> data/fleet_tles.txt + data/fleet.json
  render_fleet.py   -> frames/f_*.png  (compose video with ffmpeg; see --help)

Usage:
  python src/render_fleet.py --test 1          # single calibration frame
  python src/render_fleet.py --test 6          # 6 spread frames (quick look)
  python src/render_fleet.py                    # full render
"""
import argparse
import json
import os
import sys

import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw, ImageFont

# ------------------------------------------------------------------ CONFIG ----
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

CONFIG = dict(
    # time window (UTC). Spans ~26 h like the original's ~29 h.
    start_utc=(2026, 12, 1, 4, 10, 0),
    duration_hours=3.0,          # shorter span -> satellites move slowly, trackable
    fps=30,
    video_seconds=45,            # -> n_frames = fps * video_seconds
    # rendering
    width=1920, height=1080,
    earth_radius_km=6371.0,
    track_trail_minutes=98.0,    # length of bright orbit tail (~1 LEO orbit)
    camera_distance_factor=4.0,  # camera dist = factor * earth_radius
    camera_view_angle=36.0,      # vertical FOV (globe ~80% of frame height)
    camera_elev_deg=8.0,         # slight tilt
    camera_azim_drift_deg=18.0,  # gentle azimuth drift over whole clip
    # assets
    earth_texture="/Users/priyankashukla/Documents/miscellaneous/amazon-fires-2024/data/base_earth.png",
    star_texture="/Users/priyankashukla/Library/Caches/pyvista_3/planet3d-matlab/stars.jpg",
    # style
    track_color=(120, 225, 245),
    dot_color=(205, 245, 255),
    label_color=(135, 206, 250),  # sky blue
    bg_color=(0, 0, 0),
)

FRAMES_DIR = os.path.join(ROOT, "frames")
DATA_DIR = os.path.join(ROOT, "data")
os.makedirs(FRAMES_DIR, exist_ok=True)

FONT_CANDIDATES = [
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "/System/Library/Fonts/HelveticaNeue.ttc",
    "/System/Library/Fonts/Helvetica.ttc",
    "/Library/Fonts/Arial.ttf",
]


def load_font(size):
    for p in FONT_CANDIDATES:
        if os.path.exists(p):
            try:
                return ImageFont.truetype(p, size)
            except Exception:
                pass
    return ImageFont.load_default()


# ----------------------------------------------------------- PROPAGATION ------
def build_satellites():
    """Return (ts, sats, meta) from fleet TLEs + manifest."""
    from skyfield.api import load, EarthSatellite
    ts = load.timescale()
    with open(os.path.join(DATA_DIR, "fleet_tles.txt")) as f:
        lines = [ln.rstrip() for ln in f if ln.strip()]
    with open(os.path.join(DATA_DIR, "fleet.json")) as f:
        manifest = {m["name"]: m for m in json.load(f)["satellites"] if m.get("found")}
    sats, meta = [], []
    for i in range(0, len(lines) - 2, 3):
        name, l1, l2 = lines[i], lines[i + 1], lines[i + 2]
        sats.append(EarthSatellite(l1, l2, name, ts))
        meta.append(manifest.get(name, dict(name=name, full_name=name)))
    return ts, sats, meta


def gcrs_positions(ts, sats, times):
    """[n_sat, n_time, 3] GCRS positions in km (geocentric)."""
    out = np.empty((len(sats), len(times.tt), 3))
    for i, s in enumerate(sats):
        g = s.at(times)
        out[i] = g.position.km.T  # (n_time, 3)
    return out


def earth_rotations(times):
    """Per-time 3x3 rotation ITRS->GCRS (apply to ECEF mesh to orient in GCRS)."""
    from skyfield.framelib import itrs
    R = itrs.rotation_at(times)            # (3,3,n) : GCRS->ITRS
    if R.ndim == 2:
        R = R[:, :, None]
    return np.transpose(R, (2, 0, 1)).transpose(0, 2, 1)  # (n,3,3) ITRS->GCRS


def sun_gcrs_unit(times):
    """Low-precision sun direction in equatorial (~GCRS) frame, [n,3] unit."""
    jd = times.tt
    n = np.atleast_1d(jd) - 2451545.0
    L = np.radians((280.460 + 0.9856474 * n) % 360)
    g = np.radians((357.528 + 0.9856003 * n) % 360)
    lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2 * g)
    eps = np.radians(23.439 - 4e-7 * n)
    x = np.cos(lam)
    y = np.cos(eps) * np.sin(lam)
    z = np.sin(eps) * np.sin(lam)
    v = np.stack([x, y, z], axis=-1)
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


# ----------------------------------------------------------- GEOMETRY ---------
def make_earth_mesh(radius, nlon=720, nlat=360):
    """Equirectangular-textured sphere in ECEF with standard UV mapping."""
    lon = np.linspace(-180, 180, nlon)
    lat = np.linspace(90, -90, nlat)
    LON, LAT = np.meshgrid(np.radians(lon), np.radians(lat))
    x = radius * np.cos(LAT) * np.cos(LON)
    y = radius * np.cos(LAT) * np.sin(LON)
    z = radius * np.sin(LAT)
    grid = pv.StructuredGrid(x, y, z)
    u = (np.meshgrid(lon, lat)[0] + 180) / 360.0
    v = (90 - np.degrees(LAT)) / 180.0
    grid.active_texture_coordinates = np.c_[u.ravel(order="F"), v.ravel(order="F")]
    return grid


def make_star_sphere(radius):
    sph = pv.Sphere(radius=radius, theta_resolution=120, phi_resolution=120,
                    start_theta=0, end_theta=360)
    sph.active_texture_coordinates = _sphere_uv(sph)
    return sph


def _sphere_uv(sph):
    p = sph.points
    r = np.linalg.norm(p, axis=1)
    lat = np.degrees(np.arcsin(np.clip(p[:, 2] / r, -1, 1)))
    lon = np.degrees(np.arctan2(p[:, 1], p[:, 0]))
    return np.c_[(lon + 180) / 360.0, (90 - lat) / 180.0]


def rot_to_transform(R3):
    T = np.eye(4)
    T[:3, :3] = R3
    return T


def occluded_by_earth(cam, pt, radius):
    """True if segment cam->pt is blocked by the Earth sphere (origin, radius)."""
    cam = np.asarray(cam); pt = np.asarray(pt)
    d = pt - cam
    L = np.linalg.norm(d)
    d = d / L
    # closest approach of the ray to origin
    tca = -np.dot(cam, d)
    if tca <= 0 or tca >= L:
        return False
    dist2 = np.dot(cam, cam) - tca * tca
    return dist2 < radius * radius * 0.998  # small slack so limb sats still show


# ----------------------------------------------------------- RENDER -----------
def world_to_display(plotter, pt):
    import vtk
    c = vtk.vtkCoordinate()
    c.SetCoordinateSystemToWorld()
    c.SetValue(float(pt[0]), float(pt[1]), float(pt[2]))
    x, y = c.GetComputedDoubleDisplayValue(plotter.renderer)
    return x, y


def draw_labels(img, plotter, cam_pos, sat_pts, meta, radius, cfg):
    """Leader lines + text for visible satellites, with vertical de-confliction."""
    draw = ImageDraw.Draw(img, "RGBA")
    font = load_font(22)
    W, H = img.width, img.height
    cx, cy = W / 2, H / 2
    lc = cfg["label_color"]

    # 1) collect visible satellites in screen space
    cand = []
    for pt, m in zip(sat_pts, meta):
        if occluded_by_earth(cam_pos, pt, radius):
            continue
        dx, dy = world_to_display(plotter, pt)
        if dx is None or not np.isfinite(dx):
            continue
        px, py = dx, H - dy
        if not (-50 <= px < W + 50 and -50 <= py < H + 50):
            continue
        cand.append([px, py, m.get("name", "?")])

    th = (font.getbbox("Ag")[3] - font.getbbox("Ag")[1])
    gap = th + 7
    # 2) split left/right of globe centre, push labels radially out, de-overlap in y
    for side in (-1, +1):
        grp = [c for c in cand if (c[0] - cx) * side >= 0]
        grp.sort(key=lambda c: c[1])
        placed_y = None
        for c in grp:
            px, py, name = c
            ang = np.arctan2(py - cy, px - cx)
            lx = px + 30 * np.cos(ang)
            ly = py + 30 * np.sin(ang)
            if placed_y is not None and ly < placed_y + gap:
                ly = placed_y + gap
            placed_y = ly
            draw.line([(px, py), (lx, ly)], fill=lc + (200,), width=1)
            tw = draw.textbbox((0, 0), name, font=font)[2]
            tx = lx + 6 if side >= 0 else lx - tw - 6
            ty = ly - th / 2
            # soft shadow for legibility over the bright limb
            draw.text((tx + 1, ty + 1), name, font=font, fill=(0, 0, 0, 170))
            draw.text((tx, ty), name, font=font, fill=lc + (255,))
    return img


def setup_scene(cfg):
    pv.global_theme.allow_empty_mesh = True
    p = pv.Plotter(off_screen=True, window_size=(cfg["width"], cfg["height"]))
    p.set_background([c / 255 for c in cfg["bg_color"]])
    R = cfg["earth_radius_km"]

    # starfield background (very large, unlit)
    stars = make_star_sphere(R * 90)
    tex_s = pv.read_texture(cfg["star_texture"])
    p.add_mesh(stars, texture=tex_s, lighting=False, name="stars")

    # Earth
    earth = make_earth_mesh(R)
    tex_e = pv.read_texture(cfg["earth_texture"])
    earth_actor = p.add_mesh(earth, texture=tex_e, smooth_shading=True,
                             ambient=0.06, diffuse=1.0, specular=0.0, name="earth")

    p.remove_all_lights()
    sun = pv.Light(position=(1, 0, 0), focal_point=(0, 0, 0),
                   color="white", light_type="scene light")
    sun.positional = False
    sun.intensity = 1.15
    p.add_light(sun)
    # faint fill so the night side reads as deep blue, not pure black
    fill = pv.Light(light_type="camera light", intensity=0.10, color="white")
    p.add_light(fill)
    return p, earth_actor, sun


def render(cfg, test_frames=None):
    ts, sats, meta = build_satellites()
    from datetime import datetime, timedelta, timezone
    n_frames = cfg["fps"] * cfg["video_seconds"]
    t0 = datetime(*cfg["start_utc"], tzinfo=timezone.utc)
    secs = np.linspace(0, cfg["duration_hours"] * 3600, n_frames)
    times = ts.utc([t0.year] * n_frames, [t0.month] * n_frames, [t0.day] * n_frames,
                   [t0.hour] * n_frames, [t0.minute] * n_frames,
                   t0.second + secs)

    print(f"Propagating {len(sats)} satellites over {n_frames} frames...", flush=True)
    P = gcrs_positions(ts, sats, times)          # (n_sat, n_frame, 3) km
    Rrot = earth_rotations(times)                # (n_frame,3,3) ITRS->GCRS
    sun = sun_gcrs_unit(times)                    # (n_frame,3)

    # sanity check: subsolar longitude should track (12 - UTC_hours)*15 deg
    for fi in (0, n_frames // 2):
        s_ecef = Rrot[fi].T @ sun[fi]            # GCRS->ITRS (inverse of mesh rot)
        sublon = np.degrees(np.arctan2(s_ecef[1], s_ecef[0]))
        sublat = np.degrees(np.arcsin(np.clip(s_ecef[2], -1, 1)))
        utc_h = (cfg["start_utc"][3] + cfg["start_utc"][4] / 60
                 + secs[fi] / 3600) % 24
        expect = ((12 - utc_h) * 15 + 180) % 360 - 180
        print(f"  [check] f{fi}: subsolar lon={sublon:6.1f} (expect~{expect:6.1f}) "
              f"lat={sublat:5.1f}", flush=True)

    # trailing track index span
    dt = secs[1] - secs[0] if n_frames > 1 else 1
    trail = max(2, int(cfg["track_trail_minutes"] * 60 / dt))

    p, earth_actor, sunlight = setup_scene(cfg)
    R = cfg["earth_radius_km"]
    cam_r = cfg["camera_distance_factor"] * R

    which = range(n_frames)
    if test_frames:
        which = np.linspace(0, n_frames - 1, test_frames).astype(int)

    track_actors, dot_actor = [], None
    for fi in which:
        # camera: gentle azimuth drift, fixed distance/elevation
        az = np.radians(-40 + cfg["camera_azim_drift_deg"] * fi / max(1, n_frames - 1))
        el = np.radians(cfg["camera_elev_deg"])
        cam_pos = np.array([cam_r * np.cos(el) * np.cos(az),
                            cam_r * np.cos(el) * np.sin(az),
                            cam_r * np.sin(el)])
        p.camera.position = cam_pos.tolist()
        p.camera.focal_point = (0, 0, 0)
        p.camera.up = (0, 0, 1)
        p.camera.view_angle = cfg["camera_view_angle"]

        # earth orientation
        earth_actor.user_matrix = rot_to_transform(Rrot[fi])

        # sun light direction (from earth toward sun)
        s = sun[fi]
        sunlight.position = (s * cam_r * 5).tolist()
        sunlight.focal_point = (0, 0, 0)
        sunlight.positional = False

        # tracks + dots
        for a in track_actors:
            p.remove_actor(a, render=False)
        track_actors = []
        lo = max(0, fi - trail)
        dots = []
        for si in range(len(sats)):
            seg = P[si, lo:fi + 1]
            if len(seg) >= 2:
                line = pv.lines_from_points(seg)
                tube = line.tube(radius=R * 0.004, n_sides=6)
                a = p.add_mesh(tube, color=[c / 255 for c in cfg["track_color"]],
                               lighting=False, opacity=0.85, name=f"trk{si}")
                track_actors.append(a)
            dots.append(P[si, fi])
        dots = np.array(dots)
        for nm in ("dots_glow", "dots"):
            a = getattr(p, "_actors", {}).get(nm)
            if a is not None:
                p.remove_actor(a, render=False)
        dcloud = pv.PolyData(dots)
        glow_c = [c / 255 for c in cfg["track_color"]]
        p.add_mesh(dcloud, color=glow_c, render_points_as_spheres=True,
                   point_size=22, opacity=0.35, lighting=False, name="dots_glow")
        dot_actor = p.add_mesh(dcloud, color=[c / 255 for c in cfg["dot_color"]],
                               render_points_as_spheres=True, point_size=10,
                               lighting=False, name="dots")

        img_arr = p.screenshot(return_img=True)
        img = Image.fromarray(img_arr)
        img = draw_labels(img, p, cam_pos, dots, meta, R, cfg)
        out = os.path.join(FRAMES_DIR, f"f_{int(fi):04d}.png")
        img.save(out)
        print(f"  frame {int(fi):4d} -> {os.path.basename(out)}", flush=True)
    p.close()
    print("done.", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", type=int, default=0,
                    help="render N spread test frames instead of full clip")
    args = ap.parse_args()
    render(CONFIG, test_frames=(args.test or None))
