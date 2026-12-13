#!/bin/bash
# Render all globe frames and encode to mp4 (H.264, 14 fps, 2s end-hold).
set -e
cd /Users/priyankashukla/Documents/miscellaneous/melissa_nasa_viz
rm -f frames_globe/f*.png
echo "=== rendering frames ==="
conda run -n melissa_viz python -I scripts/build_globe.py 2>&1 | grep -viE "warning|lib\." || true
echo "frames: $(ls frames_globe/f*.png 2>/dev/null | wc -l | tr -d ' ')"
echo "=== encoding mp4 ==="
conda run -n melissa_viz ffmpeg -y -loglevel error -framerate 14 -i frames_globe/f%04d.png \
  -vf "tpad=stop_mode=clone:stop_duration=2,format=yuv420p" \
  -c:v libx264 -crf 18 -movflags +faststart output/melissa_globe.mp4
echo "ENCODE DONE"
ls -la output/melissa_globe.mp4
