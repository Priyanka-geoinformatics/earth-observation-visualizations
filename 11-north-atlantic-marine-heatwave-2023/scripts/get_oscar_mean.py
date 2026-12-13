"""Download a seasonal sample of OSCAR L4 daily surface currents (Jun-Oct 2023)
and average them into one smooth mean current field over the North Atlantic.
Currents vary slowly, so a time-mean field is enough to advect particles with
an authentic Gulf-Stream / subpolar-gyre look. -> data/oscar/mean_currents.npz

Run:  python -I scripts/get_oscar_mean.py
"""
import os, glob
import numpy as np
import xarray as xr
import earthaccess

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(HERE, "data", "oscar")
# North Atlantic framing (same box used for SST / render), in -180..180
REGION = dict(W=-82, E=12, S=8, N=68)
# sample one OSCAR day roughly every 6 days across the heatwave season
DATES = [f"2023-{m:02d}-{d:02d}" for m in range(6, 11) for d in (1, 7, 13, 19, 25)]


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    earthaccess.login(strategy="netrc")
    paths = []
    for dstr in DATES:
        local = os.path.join(OUT_DIR, f"oscar_currents_final_{dstr.replace('-','')}.nc")
        if os.path.exists(local):
            paths.append(local); continue
        r = earthaccess.search_data(short_name="OSCAR_L4_OC_FINAL_V2.0",
                                    temporal=(dstr, dstr))
        if not r:
            print("no granule for", dstr); continue
        f = earthaccess.download(r[:1], OUT_DIR)
        paths.append(str(f[0]))
        print("got", dstr, flush=True)

    print(f"averaging {len(paths)} OSCAR days ...")
    us, vs = [], []
    lon = lat = None
    for p in paths:
        ds = xr.open_dataset(p)
        # roll 0..360 -> -180..180 and subset to region
        d = ds.assign_coords(lon=(((ds.lon + 180) % 360) - 180)).sortby("lon")
        d = d.sel(lon=slice(REGION["W"], REGION["E"]),
                  lat=slice(REGION["N"], REGION["S"]) if ds.lat[0] > ds.lat[-1]
                  else slice(REGION["S"], REGION["N"]))
        u = d["u"].squeeze().values
        v = d["v"].squeeze().values
        us.append(u); vs.append(v)
        if lon is None:
            lon = d["lon"].values; lat = d["lat"].values
        ds.close()
    U = np.nanmean(np.stack(us), axis=0)
    V = np.nanmean(np.stack(vs), axis=0)
    # ensure lat ascending for RegularGridInterpolator downstream
    if lat[0] > lat[-1]:
        lat = lat[::-1]; U = U[::-1]; V = V[::-1]
    np.savez(os.path.join(OUT_DIR, "mean_currents.npz"),
             lon=lon, lat=lat, U=U.astype("f4"), V=V.astype("f4"))
    print("saved mean_currents.npz", U.shape, "lon", lon.min(), lon.max(),
          "lat", lat.min(), lat.max())
    sp = np.nanmax(np.hypot(U, V))
    print("max mean speed m/s:", float(sp))


if __name__ == "__main__":
    main()
