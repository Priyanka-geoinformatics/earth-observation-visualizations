"""Download the chosen eye-centered Freddy overpass (2023-02-15 ~01:17 UTC) and
write data/dpr/BEST.txt (path + eye lat/lon + nearest-footprint scan,ray) for
extract_dpr_subvolume.py."""
import os, csv, datetime as dt
import numpy as np, earthaccess, h5py
OUTDIR = "data/dpr"
W0, W1 = dt.datetime(2023, 2, 15, 0, 30), dt.datetime(2023, 2, 15, 2, 0)
rows = list(csv.DictReader(open("data/track/freddy_track.csv")))
tt = np.array([dt.datetime.strptime(r["time_utc"], "%Y-%m-%dT%H:%M") for r in rows])
la = np.array([float(r["lat"]) for r in rows]); lo = np.array([float(r["lon"]) for r in rows])
te = np.array([(x-dt.datetime(2023,1,1)).total_seconds() for x in tt])
mid = W0 + (W1-W0)/2
e = (mid-dt.datetime(2023,1,1)).total_seconds()
clat = float(np.interp(e, te, la)); clon = float(np.interp(e, te, lo))
earthaccess.login(strategy="netrc")
res = earthaccess.search_data(short_name="GPM_2ADPR", version="07", temporal=(W0, W1),
                              bounding_box=(clon-3, clat-3, clon+3, clat+3))
print(f"{len(res)} granule(s); storm eye ~({clat:.2f},{clon:.2f})")
path = earthaccess.download(res[:1], OUTDIR)[0]
print("downloaded", os.path.basename(path), f"{os.path.getsize(path)/1e6:.0f} MB")
with h5py.File(path, "r") as h:
    glat = h["FS/Latitude"][:]; glon = h["FS/Longitude"][:]
d = (glat-clat)**2 + (glon-clon)**2
i, j = np.unravel_index(np.argmin(d), d.shape)
print(f"nearest footprint ({glat[i,j]:.2f},{glon[i,j]:.2f}) dist {np.sqrt(d[i,j])*111:.0f} km ray {j}")
open(f"{OUTDIR}/BEST.txt","w").write(f"{path}\n{clat:.3f} {clon:.3f}\n{i} {j}\n")
print("wrote data/dpr/BEST.txt")
