import datetime

start = datetime.datetime(2025, 10, 26, 0, 0)
end   = datetime.datetime(2025, 10, 29, 12, 0)
base  = "https://gpm1.gesdisc.eosdis.nasa.gov/data/GPM_L3/GPM_3IMERGHHL.07/2025"

t = start
n = 0
with open("data/imerg/urls.txt", "w") as f:
    while t <= end:
        doy = t.timetuple().tm_yday
        mod = t.hour * 60 + t.minute
        e = t + datetime.timedelta(minutes=29, seconds=59)
        fn = (f"3B-HHR-L.MS.MRG.3IMERG.{t:%Y%m%d}-S{t:%H%M}00-"
              f"E{e:%H%M%S}.{mod:04d}.V07B.HDF5")
        f.write(f"{base}/{doy:03d}/{fn}\n")
        t += datetime.timedelta(minutes=30)
        n += 1
print(f"wrote {n} urls to data/imerg/urls.txt")
