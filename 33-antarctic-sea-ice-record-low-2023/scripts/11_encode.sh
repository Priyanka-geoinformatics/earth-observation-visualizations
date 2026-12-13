#!/usr/bin/env bash
# Encode PNG frames -> H.264 mp4 using Apple VideoToolbox (this Mac lacks libx264).
set -euo pipefail
cd "$(dirname "$0")/.."
OUT="${1:-video/antarctic_seaice_2023_1080p30.mp4}"
mkdir -p video
FFMPEG="$HOME/miniconda3/envs/melissa_viz/bin/ffmpeg"
[ -x "$FFMPEG" ] || FFMPEG="$(command -v ffmpeg)"
"$FFMPEG" -y -framerate 30 -i frames/f%05d.png \
  -c:v h264_videotoolbox -b:v 12M -pix_fmt yuv420p \
  -movflags +faststart "$OUT"
echo "wrote $OUT"
