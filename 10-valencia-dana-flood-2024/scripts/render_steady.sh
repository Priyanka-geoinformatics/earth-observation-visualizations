#!/bin/bash
# Steady-camera version: tiny 5-deg drift so the clouds are the main motion.
# Renders to frames_steady/ in process chunks, then encodes a separate mp4.
set -e
cd /Users/priyankashukla/Documents/miscellaneous/valencia_dana_2024
mkdir -p frames_steady; rm -f frames_steady/f*.png
for s in 0 100 200 300 400 500; do
  echo "=== chunk start=$s ==="
  conda run -n melissa_viz python -I -u scripts/render_globe.py --frames 600 \
    --start $s --count 100 --drift 5 --framedir frames_steady \
    2>&1 | grep -viE "warning|deprecat|lib\." || true
  echo "  frames now: $(ls frames_steady/f*.png 2>/dev/null | wc -l | tr -d ' ')"
done
N=$(ls frames_steady/f*.png 2>/dev/null | wc -l | tr -d ' ')
echo "TOTAL FRAMES: $N"
[ "$N" -eq 600 ] || { echo "ABORT: expected 600 frames"; exit 1; }
echo "=== encoding ==="
conda run -n melissa_viz ffmpeg -y -loglevel error -framerate 30 -i frames_steady/f%04d.png \
  -vf "tpad=stop_mode=clone:stop_duration=1.5,format=yuv420p" \
  -c:v h264_videotoolbox -b:v 14M -movflags +faststart output/valencia_dana_2024_QLQI_steady.mp4
echo "ENCODE DONE"; ls -la output/valencia_dana_2024_QLQI_steady.mp4
