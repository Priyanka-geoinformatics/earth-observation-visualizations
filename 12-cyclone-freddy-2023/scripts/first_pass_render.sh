#!/bin/bash
# Wait for the IMERG download to finish, then render the no-cloud first-pass
# flyover and encode it. Does NOT touch the clouds (--no-clouds), so it is safe
# to run while the MergIR cloud download is still going.
set -u
cd /Users/priyankashukla/Documents/miscellaneous/freddy_nasa_viz
PY=/Users/priyankashukla/miniconda3/envs/melissa_viz/bin/python
FF=/Users/priyankashukla/miniconda3/envs/melissa_viz/bin/ffmpeg

echo "waiting for IMERG download to finish..."
while pgrep -f download_imerg.sh >/dev/null; do sleep 20; done
N=$(ls data/imerg/*.HDF5 2>/dev/null | wc -l | tr -d ' ')
echo "IMERG finished with $N granules; rendering no-cloud first pass"

rm -f frames_globe/f*.png
$PY -I scripts/build_globe.py --no-clouds 2>&1 | grep -viE "warning|lib\.|shapely" || true
echo "frames: $(ls frames_globe/f*.png 2>/dev/null | wc -l | tr -d ' ')"

$FF -y -loglevel error -framerate 14 -i frames_globe/f%04d.png \
  -vf "tpad=stop_mode=clone:stop_duration=2,format=yuv420p" \
  -c:v h264_videotoolbox -b:v 12M -movflags +faststart output/freddy_globe_nocloud.mp4
echo "FIRST-PASS DONE -> output/freddy_globe_nocloud.mp4"
ls -la output/freddy_globe_nocloud.mp4
