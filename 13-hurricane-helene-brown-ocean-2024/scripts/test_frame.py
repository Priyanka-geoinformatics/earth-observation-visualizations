import sys, glob, numpy as np, h5py
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs, cartopy.feature as cfeature
sys.path.insert(0, "/Users/priyankashukla/Documents/miscellaneous/brown_ocean_helene/scripts")
from colormaps import imerg_cmap

PROJ="/Users/priyankashukla/Documents/miscellaneous/brown_ocean_helene"
DOM=dict(W=-95,E=-76,S=24,N=40)

files=sorted(glob.glob(f"{PROJ}/data/imerg/*.HDF5"))
f=files[len(files)//2]   # whatever's downloaded so far
print("using", f.split("/")[-1])
with h5py.File(f,'r') as h:
    lat=h['Grid/lat'][:]; lon=h['Grid/lon'][:]
    p=h['Grid/precipitation'][0].astype('f4')   # (lon,lat)
p=p.T                                            # -> (lat,lon)
p=np.ma.masked_where((p<0.1),p)

# subset to domain for speed
ix=np.where((lon>=DOM['W'])&(lon<=DOM['E']))[0]
iy=np.where((lat>=DOM['S'])&(lat<=DOM['N']))[0]
lon2,lat2=lon[ix],lat[iy]
p=p[np.ix_(iy,ix)]

proj=ccrs.NearsidePerspective(central_longitude=-85,central_latitude=32,satellite_height=2.5e6)
fig=plt.figure(figsize=(16,9),dpi=120)
ax=plt.axes(projection=proj)
ax.set_extent([DOM['W'],DOM['E'],DOM['S'],DOM['N']],crs=ccrs.PlateCarree())
ax.add_feature(cfeature.OCEAN.with_scale('50m'),facecolor="#0a1a33")
ax.add_feature(cfeature.LAND.with_scale('50m'),facecolor="#2b2b2b")
ax.add_feature(cfeature.STATES.with_scale('50m'),edgecolor="#777",linewidth=0.5)
ax.add_feature(cfeature.COASTLINE.with_scale('50m'),edgecolor="#999",linewidth=0.6)
m=ax.pcolormesh(lon2,lat2,p,transform=ccrs.PlateCarree(),cmap=imerg_cmap(),vmin=0.1,vmax=30,shading='auto')
cb=fig.colorbar(m,ax=ax,shrink=0.5,pad=0.01); cb.set_label("Rain rate (mm/hr)",color='w')
cb.ax.yaxis.set_tick_params(color='w'); plt.setp(plt.getp(cb.ax,'yticklabels'),color='w')
fig.patch.set_facecolor('black'); ax.set_facecolor('black')
out=f"{PROJ}/frames/TEST_imerg_pipeline.png"
fig.savefig(out,facecolor='black',bbox_inches='tight'); print("saved",out)
