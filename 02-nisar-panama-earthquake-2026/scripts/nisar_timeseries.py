#!/usr/bin/env python3
"""REAL cumulative LOS time-series for the 2026 Azuero-Sona Mw 7.7 earthquake,
from a chain of consecutive NISAR GUNW 12-day interferograms (descending path 141).
At each interval we read the unwrapped phase at a near-fault point P relative to a
far reference point R, convert to LOS cm, and cumulatively sum across the chain."""
import os, json, numpy as np, h5py
from pyproj import Transformer
import earthaccess

OUT = "/Users/priyankashukla/Documents/miscellaneous/"
WL  = 0.2439                          # L-band wavelength (m)
P_LONLAT = (-80.88, 7.42)             # near-fault point (SW lobe: +166 cm coseismic, coh 0.63)
WIN = 3                               # +/- pixels window (median) for robustness
# Reference = scene median of coherent pixels (no undeformed point exists in-frame).
EPI = (-80.769, 7.587)

# consecutive 12-day pairs (date1, date2, url)
CHAIN = [
 ("20260822","20260903","NISAR_L2_PR_GUNW_028_141_D_085_029_2000_SH_20260822T235336_20260822T235349_20260903T235335_20260903T235348_P05023_N_P_J_001"),
 ("20260903","20260915","NISAR_L2_PR_GUNW_029_141_D_085_030_2000_SH_20260903T235335_20260903T235348_20260915T235335_20260915T235348_P05023_N_P_J_001"),
 ("20260915","20260927","NISAR_L2_PR_GUNW_030_141_D_085_031_2000_SH_20260915T235335_20260915T235348_20260927T235335_20260927T235348_P05023_N_P_J_001"),
 ("20260927","20261009","NISAR_L2_PR_GUNW_031_141_D_085_032_2000_SH_20260927T235335_20260927T235348_20261009T235335_20261009T235349_P05023_N_P_J_001"),
 ("20261009","20261021","NISAR_L2_PR_GUNW_032_141_D_085_033_2000_SH_20261009T235335_20261009T235349_20261021T235335_20261021T235349_P05023_N_P_J_001"),
]
URLBASE="https://nisar.asf.earthdatacloud.nasa.gov/NISAR/NISAR_L2_GUNW_PROVISIONAL_V1/"

def download(gran):
    local=os.path.join(OUT,gran+".h5")
    if os.path.exists(local) and os.path.getsize(local)>1e8: return local
    url=f"{URLBASE}{gran}/{gran}.h5"
    print("  downloading",gran[:55],"...",flush=True)
    s=earthaccess.get_requests_https_session()
    tmp=local+".part"
    with s.get(url,stream=True,allow_redirects=True,timeout=180) as r:
        r.raise_for_status()
        with open(tmp,"wb") as f:
            for c in r.iter_content(1<<22): f.write(c)
    os.replace(tmp,local); return local

def sample(path, p_utm):
    f=h5py.File(path,"r"); unw=None
    def v(n,o):
        nonlocal unw
        if isinstance(o,h5py.Dataset) and n.lower().endswith("unwrappedphase"): unw=n
    f.visititems(v)
    pol=unw.rsplit("/",1)[0]; grp=pol.rsplit("/",1)[0]
    X=f[grp+"/xCoordinates"][:]; Y=f[grp+"/yCoordinates"][:]
    phase=f[unw][:].astype("float32")
    cpath=pol+"/coherenceMagnitude"; coh=f[cpath][:].astype("float32") if (cpath in f and f[cpath].shape==phase.shape) else None
    los=-phase*WL/(4*np.pi)*100.0
    scene_med=float(np.nanmedian(np.where((coh<0.3) if coh is not None else False, np.nan, los)))  # zero-level
    ex,ey=p_utm; ix=int(np.argmin(np.abs(X-ex))); iy=int(np.argmin(np.abs(Y-ey)))
    ys=slice(max(0,iy-WIN),iy+WIN+1); xs=slice(max(0,ix-WIN),ix+WIN+1)
    w=los[ys,xs].copy()
    if coh is not None: w=np.where(coh[ys,xs]<0.25,np.nan,w)
    vp=float(np.nanmedian(w)); sp=float(np.nanstd(w)); f.close()
    return vp-scene_med, sp                   # LOS(P) relative to scene median, + scatter

def main():
    earthaccess.login(strategy="netrc")
    tr=Transformer.from_crs(4326,32617,always_xy=True)
    p_utm=tr.transform(*P_LONLAT)
    dates=[CHAIN[0][0]]+[c[1] for c in CHAIN]   # 6 epochs
    disp=[0.0]; err=[0.0]; cum=0.0; cue=0.0
    for d1,d2,gran in CHAIN:
        p=download(gran)
        inc,sc=sample(p,p_utm)
        cum+=inc; cue=float(np.hypot(cue,sc))
        disp.append(float(cum)); err.append(float(cue))
        print("  %s -> %s : interval LOS %+7.2f cm | cumulative %+7.2f cm"%(d1,d2,inc,cum),flush=True)
    json.dump({"dates":dates,"disp":[float(x) for x in disp],"err":[float(x) for x in err],
               "P":list(P_LONLAT),"EPI":list(EPI)}, open(OUT+"timeseries_real.json","w"),indent=2)
    print("WROTE timeseries_real.json"); return dates,disp,err

if __name__=="__main__":
    main()
