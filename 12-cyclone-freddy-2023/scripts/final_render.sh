#!/bin/bash
# Wait for the MergIR cloud download to finish, then render the FULL flyover
# (earth + IR cloud deck + IMERG rain + track) and encode -> output/freddy_globe.mp4
set -u
cd /Users/priyankashukla/Documents/miscellaneous/freddy_nasa_viz
PY=/Users/priyankashukla/miniconda3/envs/melissa_viz/bin/python
FF=/Users/priyankashukla/miniconda3/envs/melissa_viz/bin/ffmpeg

echo "waiting for MergIR cloud download to finish..."
while pgrep -f download_mergir.py >/dev/null; do sleep 30; done
echo "clouds done: $(ls data/mergir/cache/*.npy 2>/dev/null | wc -l | tr -d ' ') slices; clouds.npz=$(du -h data/mergir/clouds.npz 2>/dev/null | cut -f1)"
echo "rendering full flyover WITH clouds"

rm -f frames_globe/f*.png
$PY -I scripts/build_globe.py 2>&1 | grep -viE "warning|lib\.|shapely" || true
echo "frames: $(ls frames_globe/f*.png 2>/dev/null | wc -l | tr -d ' ')"

$FF -y -loglevel error -framerate 14 -i frames_globe/f%04d.png \
  -vf "tpad=stop_mode=clone:stop_duration=2,format=yuv420p" \
  -c:v h264_videotoolbox -b:v 12M -movflags +faststart output/freddy_globe.mp4
echo "FINAL DONE -> output/freddy_globe.mp4"
ls -la output/freddy_globe.mp4
