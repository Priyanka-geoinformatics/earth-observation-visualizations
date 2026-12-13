"""Subset already-downloaded MERRA-2 files into one compact global .npz for the
globe render. Reads each variable CONTIGUOUSLY (fast) then downsamples in NumPy
(strided netCDF reads are pathologically slow, so never slice on read).

  conda run -n melissa_viz python -I -u scripts/subset.py
"""
import os, datetime as dt
import numpy as np
import netCDF4 as nc

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")

DAYS = [dt.date(2024, 10, d) for d in (27, 28, 29, 30, 31)]
STRIDE = 2            # horizontal downsample
LEV0 = 36            # 1=TOA .. 72=surface; 36 ~ 18-20 km


def read_var(ds, name, lev_slice):
    """Read full horizontal field for the level slice, then stride in NumPy."""
    a = ds.variables[name][:, lev_slice, :, :]          # (time, lev, lat, lon)
    return np.asarray(a[:, :, ::STRIDE, ::STRIDE], dtype="float32")


def main():
    qls, qis, hs, times = [], [], [], []
    lat = lon = lev = None
    for d in DAYS:
        fn = os.path.join(DATA, f"MERRA2_400.inst3_3d_asm_Nv.{d:%Y%m%d}.nc4")
        ds = nc.Dataset(fn)
        ls = slice(LEV0 - 1, 72)
        qls.append(read_var(ds, "QL", ls))
        qis.append(read_var(ds, "QI", ls))
        hs.append(read_var(ds, "H", ls))
        t = ds.variables["time"]
        base = dt.datetime.strptime(t.units.split("since")[1].strip()[:16], "%Y-%m-%d %H:%M")
        times += [np.datetime64(base + dt.timedelta(minutes=int(m))) for m in t[:]]
        lat = np.asarray(ds.variables["lat"][::STRIDE], "float32")
        lon = np.asarray(ds.variables["lon"][::STRIDE], "float32")
        lev = np.asarray(ds.variables["lev"][ls], "float32")
        ds.close()
        print("subset", d, qls[-1].shape, flush=True)

    QL = np.concatenate(qls, 0); QI = np.concatenate(qis, 0); H = np.concatenate(hs, 0)
    times = np.array(times)
    out = os.path.join(DATA, "dana_qlqi_global.npz")
    np.savez_compressed(out, QL=QL, QI=QI, H=H, lat=lat, lon=lon, lev=lev,
                        time=times.astype("datetime64[s]").astype("int64"))
    print("SAVED", out, "QL", QL.shape, "times", len(times), flush=True)


if __name__ == "__main__":
    main()
