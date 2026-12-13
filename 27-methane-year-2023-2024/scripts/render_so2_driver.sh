#!/bin/zsh
# Chunked SO2 render to dodge the GL-leak crash: 120 frames per subprocess, resumable.
cd /Users/priyankashukla/Documents/miscellaneous/methane_viz
PY=/Users/priyankashukla/miniconda3/envs/melissa_viz/bin/python
OUT=frames/seq_so2
CHUNK=120
NFRAMES=379   # (64 steps - 1) * FPD(6) + 1
start=0
while [ $start -lt $NFRAMES ]; do
  echo "=== chunk start=$start count=$CHUNK ==="
  $PY scripts/render_globe_so2.py --all --start $start --count $CHUNK 2>&1 \
    | grep -vE "rasterio|RuntimeWarning|external_backend|Referenced|Reason|dlopen|no such|Warning|vtk"
  start=$((start+CHUNK))
done
n=$(ls $OUT/f*.png 2>/dev/null | wc -l | tr -d ' ')
echo "ALL CHUNKS DONE: $n frames in $OUT"
