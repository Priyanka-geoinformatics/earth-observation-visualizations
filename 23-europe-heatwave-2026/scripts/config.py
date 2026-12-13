"""Config for the Europe June-2026 heatwave visualization.

NASA-AMS style: MERRA-2 2 m temperature as a filled colour field + 10 m winds as
flowing particle streaks, on an orthographic globe. The event: Western Europe's
hottest June on record (Copernicus) -- a blocking ridge / heat dome built from
17 June 2026, peaked 23-28 June (France, Spain, Netherlands, Hungary, Austria all
set records), and broke ~1 July.
"""
import datetime as dt

PROJ = "/Users/priyankashukla/Documents/miscellaneous/europe_heatwave_2026"
DATA = PROJ + "/data"
MERRA_DIR = DATA + "/merra2"
FRAMES_DIR = PROJ + "/frames/seq"
SIM_DIR = PROJ + "/frames/sim"
OUTPUT_DIR = PROJ + "/output"

BASEMAP_TIF = "/Users/priyankashukla/Documents/miscellaneous/6 brown_ocean_helene/data/basemap/GRAY_HR_SR_OB_DR.tif"

# ---------------- data product ----------------
MERRA_SHORT = "M2T1NXSLV"
MERRA_VER = "5.12.4"
TEMPORAL = ("2026-06-15", "2026-07-02")

# ---------------- render quality ----------------
DPI = 160             # 16x9 -> 2560x1440
BITRATE = "16M"

# ---------------- time / frames ----------------
T0 = dt.datetime(2026, 6, 15, 0, 0)   # UTC
T1 = dt.datetime(2026, 7, 2, 0, 0)    # UTC  (17 days)
FPS = 30
NFRAMES = 2040                        # 68 s

# ---------------- camera (orthographic globe, slow push-in) ----------------
CAM0 = dict(lon=9.0, lat=49.0, height=5.1e6)   # start: wide, Europe + Atlantic + N Africa
CAM1 = dict(lon=5.0, lat=47.0, height=4.0e6)   # end: closer on Western Europe

# ---------------- temperature field ----------------
TEMP_MIN = 4.0        # degrees C (deep blue)
TEMP_MAX = 42.0       # degrees C (deep red)
TEMP_ALPHA = 0.86     # let terrain texture show through slightly

# ---------------- wind particles ----------------
PART_DOMAIN = dict(W=-42.0, E=46.0, S=27.0, N=74.0)   # spawn region (Europe +)
N_PART = 10000
HIST = 14             # trail length (frames)
SPEED_K = 0.010       # deg per (m/s) per frame
AGE_MIN, AGE_MAX = 40, 110

# full names spelled out (viz label rule); dx,dy are label offsets in degrees
CITIES = {
    "Paris":     dict(lon=2.35, lat=48.86, dx=0.6, dy=-1.1),
    "Madrid":    dict(lon=-3.70, lat=40.42, dx=0.6, dy=0.3),
    "London":    dict(lon=-0.13, lat=51.51, dx=-7.2, dy=0.3),
    "Rome":      dict(lon=12.50, lat=41.90, dx=0.6, dy=0.3),
    "Berlin":    dict(lon=13.40, lat=52.52, dx=0.7, dy=0.4),
    "Amsterdam": dict(lon=4.90, lat=52.37, dx=0.6, dy=1.0),
}
