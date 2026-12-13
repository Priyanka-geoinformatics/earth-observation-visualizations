#!/bin/bash
# Fetch Natural Earth I (shaded relief + water) HR raster, downsample to a PNG texture.
set -e
cd /Users/priyankashukla/Documents/miscellaneous/melissa_nasa_viz
mkdir -p data/basemap
echo "=== downloading Natural Earth HR raster ==="
curl -sL --max-time 600 -o data/basemap/ne.zip "https://naturalearth.s3.amazonaws.com/10m_raster/NE1_HR_LC_SR_W.zip"
ls -la data/basemap/ne.zip
echo "=== unzip ==="
cd data/basemap && unzip -o ne.zip >/dev/null && cd /Users/priyankashukla/Documents/miscellaneous/melissa_nasa_viz
TIF=$(find data/basemap -iname "*.tif" | head -1)
echo "tif: $TIF"
conda run -n melissa_viz python -I scripts/downsample_tif.py "$TIF"
echo "TEXTURE DONE"
ls -la data/basemap/earth.png