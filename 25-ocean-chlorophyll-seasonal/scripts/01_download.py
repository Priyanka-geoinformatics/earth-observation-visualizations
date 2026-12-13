#!/usr/bin/env python
"""Download the 12 MODIS-Aqua monthly-climatology chlor_a 9km files."""
import earthaccess, pathlib, sys

DATA = pathlib.Path(__file__).resolve().parents[1] / "data"
DATA.mkdir(exist_ok=True)

auth = earthaccess.login(strategy="netrc")
if not auth.authenticated:
    sys.exit("earthaccess login failed")

results = earthaccess.search_data(
    short_name="MODISA_L3m_CHL", version="2022.0",
    granule_name="*.MC.CHL.chlor_a.9km.nc",
)
# keep only granules whose file is the 9km monthly-climatology product
keep = []
for g in results:
    links = [u for u in g.data_links() if u.endswith(".MC.CHL.chlor_a.9km.nc")]
    if links:
        keep.append(g)
print(f"found {len(keep)} monthly-climatology granules", flush=True)
for g in keep:
    print("  ", g.data_links()[0].split("/")[-1], flush=True)

files = earthaccess.download(keep, local_path=str(DATA))
print("DOWNLOADED:", flush=True)
for f in sorted(DATA.glob("*.MC.CHL.chlor_a.9km.nc")):
    print(f"  {f.name}  {f.stat().st_size/1e6:.1f} MB", flush=True)
