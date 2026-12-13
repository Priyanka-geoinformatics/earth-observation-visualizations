#!/bin/bash
# Render 600 frames in 100-frame chunks (each a fresh process so the VTK volume
# GL-texture leak can't accumulate past ~194), then encode a 16:9 LinkedIn mp4.
set -e
cd /Users/priyankashukla/Documents/miscellaneous/valencia_dana_2024
rm -f frames/f*.png
for s in 0 100 200 300 400 500; do
  echo "=== chunk start=$s ==="
  conda run -n melissa_viz python -I -u scripts/render_globe.py --frames 600 --start $s --count 100 \
    2>&1 | grep -viE "warning|deprecat|lib\." || true
  echo "  frames now: $(ls frames/f*.png 2>/dev/null | wc -l | tr -d ' ')"
done
N=$(ls frames/f*.png 2>/dev/null | wc -l | tr -d ' ')
echo "TOTAL FRAMES: $N"
[ "$N" -eq 600 ] || { echo "ABORT: expected 600 frames"; exit 1; }
echo "=== encoding ==="
conda run -n melissa_viz ffmpeg -y -loglevel error -framerate 30 -i frames/f%04d.png \
  -vf "tpad=stop_mode=clone:stop_duration=1.5,format=yuv420p" \
  -c:v h264_videotoolbox -b:v 14M -movflags +faststart output/valencia_dana_2024_QLQI.mp4
echo "ENCODE DONE"; ls -la output/valencia_dana_2024_QLQI.mp4
