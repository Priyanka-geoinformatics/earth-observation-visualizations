#!/usr/bin/env bash
set -euo pipefail
PROJ="/Users/priyankashukla/Documents/miscellaneous/europe_heatwave_2026"
BR="$(python -c 'import sys; sys.path.insert(0,"'"$PROJ"'/scripts"); import config as C; print(C.BITRATE)')"
ffmpeg -y -framerate 30 -i "$PROJ/frames/seq/frame_%05d.png" \
  -c:v h264_videotoolbox -b:v "$BR" -pix_fmt yuv420p -color_range tv \
  "$PROJ/output/europe_heatwave_2026.mp4"
echo "WROTE $PROJ/output/europe_heatwave_2026.mp4"
