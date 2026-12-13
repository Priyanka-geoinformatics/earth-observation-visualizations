#!/bin/bash
# Render all following-camera globe frames (earth + clouds + rainfall + track)
# for Cyclone Freddy and encode to MP4 (1080p, h264_videotoolbox like the Melissa build).
set -e
cd /Users/priyankashukla/Documents/miscellaneous/freddy_nasa_viz
PY=/Users/priyankashukla/miniconda3/envs/melissa_viz/bin/python
FF=/Users/priyankashukla/miniconda3/envs/melissa_viz/bin/ffmpeg
rm -f frames_globe/f*.png
echo "=== rendering frames ==="
$PY -I scripts/build_globe.py 2>&1 | grep -viE "warning|lib\.|shapely" || true
echo "frames: $(ls frames_globe/f*.png 2>/dev/null | wc -l | tr -d ' ')"
echo "=== encoding mp4 ==="
$FF -y -loglevel error -framerate 14 -i frames_globe/f%04d.png \
  -vf "tpad=stop_mode=clone:stop_duration=2,format=yuv420p" \
  -c:v h264_videotoolbox -b:v 12M -movflags +faststart output/freddy_globe.mp4
echo "ENCODE DONE"
ls -la output/freddy_globe.mp4
