"""Central configuration for the Santiago atmospheric-river IMERG visualization.

Event: an El Nino-intensified atmospheric river produced the wettest October on
record for Santiago, Chile. Rain built over ~Oct 2-8, peaked Oct 8, and flash
floods / mudslides swept the Las Condes foothills; a disaster zone was declared
Oct 9, 2026.

Recreates the NASA-SVS "Near Real-Time Global Precipitation" look (IMERG precip
over shaded relief), reframed as a regional near-side-perspective globe and with
the signature rain-vs-snow split (rain in the valley, snow up the cordillera).
"""
import datetime as dt

PROJ = "/Users/priyankashukla/Documents/miscellaneous/santiago_ar_2026"
DATA = PROJ + "/data"
IMERG_DIR = DATA + "/imerg"
FRAMES_DIR = PROJ + "/frames/seq"
OUTPUT_DIR = PROJ + "/output"

# Global Gray Earth shaded relief (Natural Earth) reused read-only from the Helene project.
BASEMAP_TIF = "/Users/priyankashukla/Documents/miscellaneous/6 brown_ocean_helene/data/basemap/GRAY_HR_SR_OB_DR.tif"

# ---------------- data product ----------------
# IMERG Late Run (near-real-time theme; Final Run for Oct 2026 won't publish until ~Feb 2027)
IMERG_SHORT = "GPM_3IMERGHHL"
IMERG_VER = "07"

# ---------------- space ----------------
# Data crop domain (W, E, S, N): wide enough to show the AR filament crossing the
# SE Pacific and slamming into the Andes.
DOMAIN = dict(W=-110.0, E=-62.0, S=-48.0, N=-16.0)

# Relief basemap crop: much wider than DOMAIN so the shaded relief fills the whole
# visible globe disk (no rectangular "data window" edge behind the precip).
BASE_DOMAIN = dict(W=-150.0, E=-18.0, S=-82.0, N=12.0)

# Near-side-perspective camera: centred just west of Santiago over the Pacific so
# the incoming moisture filament fills the left and the Andes wall sits right-of-centre.
CAM = dict(lon=-76.0, lat=-34.0, height=4.2e6)

# Cinematic camera keyframes: a slow push-in + slight drift toward Santiago over the
# whole clip (NASA-SVS style). Linearly interpolated per frame.
CAM0 = dict(lon=-78.0, lat=-34.2, height=5.0e6)   # start: wide, shows the AR out over the Pacific
CAM1 = dict(lon=-73.0, lat=-33.6, height=3.7e6)   # end: closer on central Chile / the Andes

SANTIAGO = (-70.65, -33.45)   # (lon, lat)

# full names spelled out (viz label rule); dx,dy are label text offsets in degrees
# to keep the tight Santiago cluster legible.
CITIES = {
    "Santiago":   dict(lon=-70.65, lat=-33.45, dx=0.6, dy=0.0),
    "Valparaiso": dict(lon=-71.63, lat=-33.05, dx=-5.6, dy=0.9),
    "Mendoza":    dict(lon=-68.84, lat=-32.89, dx=0.6, dy=0.9),
}

# ---------------- time ----------------
T0 = dt.datetime(2026, 10, 1, 0, 0)    # UTC
T1 = dt.datetime(2026, 10, 10, 0, 0)   # UTC  (9 days)
TEMPORAL = ("2026-10-01", "2026-10-10")

FPS = 30
# 9 days of half-hourly data = 432 granules. 5 frames/granule -> 2160 frames = 72 s.
FRAMES_PER_STEP = 5

# ---------------- render quality ----------------
DPI = 160             # 16x9 figure -> 2560x1440 (QHD)
BITRATE = "16M"

# ---------------- precip styling ----------------
RAIN_MIN = 0.1        # mm/hr, below this is transparent
RAIN_MAX = 20.0       # mm/hr, colour-ramp saturation (moderate rain reaches green/yellow)
LIQUID_PROB_SPLIT = 50.0   # probabilityLiquidPrecipitation (%). below -> snow
# NASA-SVS glow: translucent light rain -> opaque heavy rain, soft bloom, upsampled.
ALPHA_FULL = 5.0      # mm/hr at which precip reaches full opacity
ALPHA_MAX = 0.96      # peak opacity of the sharp precip layer
ALPHA_FLOOR = 0.30    # minimum opacity for just-detectable rain (so light rain still reads)
GLOW_ALPHA = 0.42     # opacity of the blurred bloom layer underneath
GLOW_SIGMA = 2.4      # gaussian blur (upsampled-grid cells) for the bloom
UPSAMPLE = 3          # smooth the 0.1-deg field before display

# ---------------- day/night shading (SVS terminator) ----------------
NIGHT_MIN = 0.30      # night-side brightness multiplier on the basemap
TERMINATOR_SOFT = 8.0 # degrees of solar-zenith softening across the terminator

# Local time offset for the on-screen clock (Chile Standard, UTC-3 in Oct 2026).
LOCAL_TZ_OFFSET_H = -3
LOCAL_TZ_LABEL = "Chile Standard Time"
