#!/bin/bash
# Render all 4-layer globe frames (earth + clouds + rainfall + track) and encode.
set -e
cd /Users/priyankashukla/Documents/miscellaneous/melissa_nasa_viz
rm -f frames_globe2/f*.png
echo "=== rendering frames ==="
conda run -n melissa_viz python -I scripts/build_globe2.py 2>&1 | grep -viE "warning|lib\." || true
echo "frames: $(ls frames_globe2/f*.png 2>/dev/null | wc -l | tr -d ' ')"
echo "=== encoding mp4 ==="
conda run -n melissa_viz ffmpeg -y -loglevel error -framerate 14 -i frames_globe2/f%04d.png \
  -vf "tpad=stop_mode=clone:stop_duration=2,format=yuv420p" \
  -c:v h264_videotoolbox -b:v 12M -movflags +faststart output/melissa_globe_clouds.mp4
echo "ENCODE DONE"
ls -la output/melissa_globe_clouds.mp4
