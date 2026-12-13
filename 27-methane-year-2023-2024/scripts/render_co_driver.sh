#!/bin/zsh
# Chunked CO render to dodge the GL-leak crash: 120 frames per subprocess, resumable.
cd /Users/priyankashukla/Documents/miscellaneous/methane_viz
PY=/Users/priyankashukla/miniconda3/envs/melissa_viz/bin/python
OUT=frames/seq_co
CHUNK=120
NFRAMES=729
start=0
while [ $start -lt $NFRAMES ]; do
  echo "=== chunk start=$start count=$CHUNK ==="
  $PY scripts/render_globe_co.py --all --start $start --count $CHUNK 2>&1 \
    | grep -vE "rasterio|RuntimeWarning|external_backend|Referenced|Reason|dlopen|no such|Warning|vtk"
  start=$((start+CHUNK))
done
n=$(ls $OUT/f*.png 2>/dev/null | wc -l | tr -d ' ')
echo "ALL CHUNKS DONE: $n frames in $OUT"
