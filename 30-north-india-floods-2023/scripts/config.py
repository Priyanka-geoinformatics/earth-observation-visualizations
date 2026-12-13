"""Config for the North India July-2023 flood visualization.

A recreation of NASA SVS #3850 ("Extreme Russian Fires and Pakistan Floods Linked
Meteorologically"), re-centered on India. Same look: MERRA-2 2-meter temperature as
a filled SVS-rainbow colour field + 10-meter winds as flowing white particle streaks
on an orthographic globe, with a rainfall "gauge" callout (NASA GPM IMERG) over the
flood zone -- exactly like the Daily-Rainfall bar in the original.

The event: in early-mid July 2023 an upper-level western disturbance (a mid-latitude
Rossby-wave trough) tracked unusually far south and collided with an active monsoon
trough over northwest India. The coupling dumped record rain on Himachal Pradesh and
Delhi (Delhi's wettest July day since 1982 on 9 July; the Yamuna hit an all-time high
~208.66 m on 13 July), with deadly flash floods and landslides across the northwest.
"""
import datetime as dt

PROJ = "/Users/priyankashukla/Documents/miscellaneous/india_floods_2023"
DATA = PROJ + "/data"
MERRA_DIR = DATA + "/merra2"
IMERG_DIR = DATA + "/imerg"
FRAMES_DIR = PROJ + "/frames/seq"
SIM_DIR = PROJ + "/frames/sim"
OUTPUT_DIR = PROJ + "/output"

BASEMAP_TIF = "/Users/priyankashukla/Documents/miscellaneous/6 brown_ocean_helene/data/basemap/GRAY_HR_SR_OB_DR.tif"
SOI_SHP = "/Users/priyankashukla/Documents/miscellaneous/India/91/STATE_BOUNDARY.shp"

# ---------------- data products ----------------
MERRA_SHORT = "M2T1NXSLV"       # MERRA-2 hourly single-level (T2M, U10M, V10M)
MERRA_VER = "5.12.4"
IMERG_SHORT = "GPM_3IMERGDF"    # IMERG Final Run, daily (July 2023 -> Final is published)
IMERG_VER = "07"
TEMPORAL = ("2023-07-01", "2023-07-16")

# ---------------- render quality ----------------
DPI = 140             # 16x9 -> 2240x1260 (HD; speed)
BITRATE = "16M"

# ---------------- time / frames ----------------
T0 = dt.datetime(2023, 7, 1, 0, 0)    # UTC
T1 = dt.datetime(2023, 7, 16, 0, 0)   # UTC  (15 days)
FPS = 30
NFRAMES = 1920                        # 64 s

# ---------------- camera (orthographic globe, slow push-in on NW India) ----------------
# start wide: whole subcontinent + Arabian Sea / Bay of Bengal moisture sources +
# the mid-latitude source of the western disturbance to the NW.
CAM0 = dict(lon=80.0, lat=22.5, height=6.0e6)
CAM1 = dict(lon=78.5, lat=28.5, height=4.8e6)   # end: closer on Himachal / Delhi

# ---------------- temperature field ----------------
TEMP_MIN = 18.0       # degrees C (deep blue: cool monsoon / disturbance / high terrain)
TEMP_MAX = 44.0       # degrees C (deep red: hot NW plains)
TEMP_ALPHA = 0.86

# ---------------- wind particles ----------------
# Whole-globe spawn so white wind streaks cover the full visible disk, as in SVS #3850.
# (MERRA-2 wind is already global; far-side particles are auto-culled when they project
# off the disk. Equal-area latitude sampling keeps them from bunching at the poles.)
PART_DOMAIN = dict(W=-180.0, E=180.0, S=-88.0, N=88.0)
N_PART = 42000
HIST = 14             # trail length (frames)
SPEED_K = 0.010       # deg per (m/s) per frame
AGE_MIN, AGE_MAX = 40, 110

# ---------------- rainfall gauge (3850-style callout) ----------------
# box-mean daily rainfall over the Himachal Pradesh -> Delhi flood corridor.
GAUGE_BOX = dict(W=75.8, E=78.4, S=28.6, N=32.4)
GAUGE_MARK = dict(lon=77.1, lat=30.5)   # where the callout box sits on the globe
RAIN_VMAX = 75.0      # millimeters per day (gauge top) -- box-mean peaks ~60 on 8 Jul
RAIN_TICK = 15.0      # tick spacing

# ---------------- rainfall overlay painted on the globe ----------------
# Full IMERG rain field composited over the temperature globe (individual grid
# cells in the monsoon core reach far above the box-mean, so vmax is higher).
RAIN_FIELD_MIN = 3.0      # millimeters per day: below this the overlay is clear
RAIN_FIELD_VMAX = 120.0   # millimeters per day: overlay saturates at the hot end
RAIN_ALPHA = 0.90         # peak overlay opacity over heavy rain

# full names spelled out (viz label rule); dx,dy are label offsets in degrees
CITIES = {
    "New Delhi":  dict(lon=77.21, lat=28.61, dx=0.6, dy=-1.1),
    "Shimla":     dict(lon=77.17, lat=31.10, dx=0.6, dy=0.4),
    "Chandigarh": dict(lon=76.78, lat=30.73, dx=-6.6, dy=0.2),
    "Mumbai":     dict(lon=72.88, lat=19.08, dx=0.6, dy=-0.2),
    "Kolkata":    dict(lon=88.36, lat=22.57, dx=0.6, dy=0.3),
}

TITLE = "North India's July 2023 Floods"
SUBTITLE = "July 2023  ·  A western disturbance collides with the monsoon over Himachal and Delhi"
CREDIT = "2-meter air temperature and 10-meter winds from NASA MERRA-2 reanalysis; rainfall from NASA GPM IMERG"
