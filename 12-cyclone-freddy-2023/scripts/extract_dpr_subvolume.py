"""Extract a compact 3D precip sub-volume around Freddy's eye from the winning
2A-DPR granule (data/dpr/BEST.txt), with physically correct bin altitudes, and
save it as data/dpr/freddy_dpr_volume.npz for the PyVista renderer.

Run with:  python -I scripts/extract_dpr_subvolume.py
"""
import numpy as np, h5py, os

BEST = "data/dpr/BEST.txt"
OUT = "data/dpr/freddy_dpr_volume.npz"
ALONG = 90                 # +/- scans around the eye (~ +/-350 km)
BIN_M = 125.0              # DPR FS range-bin spacing


def main():
    lines = open(BEST).read().split("\n")
    path = lines[0].strip()
    clat, clon = map(float, lines[1].split())
    i0, j0 = map(int, lines[2].split())
    print(f"granule: {os.path.basename(path)}\n eye ({clat:.2f},{clon:.2f}) at scan {i0}, ray {j0}")

    with h5py.File(path, "r") as h:
        fs = h["FS"]
        print(" FS/PRE keys:", list(fs["PRE"].keys()))
        nscan = fs["Latitude"].shape[0]
        a = max(0, i0 - ALONG); b = min(nscan, i0 + ALONG)
        lat = fs["Latitude"][a:b, :]
        lon = fs["Longitude"][a:b, :]
        pr = fs["SLV/precipRate"][a:b, :, :]           # (ns,49,176) mm/hr
        psurf = fs["SLV/precipRateNearSurface"][a:b, :]
        height = fs["PRE/height"][a:b, :, :]            # (ns,49,176) m above ellipsoid
        elev = fs["PRE/elevation"][a:b, :]              # (ns,49) surface elevation m

    alt = (height / 1000.0).astype(np.float32)          # km
    pr = np.where(pr < 0, 0.0, pr).astype(np.float32)
    pr[alt < 0] = 0.0                                    # drop below-sea-level bins

    np.savez_compressed(OUT, lon=lon.astype(np.float32), lat=lat.astype(np.float32),
                        precip=pr, alt=alt.astype(np.float32),
                        psurf=np.where(psurf < 0, 0, psurf).astype(np.float32),
                        eye=np.array([clat, clon], np.float32))
    wet = (pr > 0.3).sum()
    print(f" sub-volume {pr.shape}  wet voxels(>0.3 mm/h): {wet:,}  "
          f"max precip {pr.max():.0f} mm/h  max echo top {alt[pr>0.3].max():.1f} km")
    print(f" -> {OUT} ({os.path.getsize(OUT)/1e6:.0f} MB)")


if __name__ == "__main__":
    main()
