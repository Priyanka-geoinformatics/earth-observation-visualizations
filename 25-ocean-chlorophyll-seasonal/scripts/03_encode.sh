#!/bin/bash
# Encode frames -> mp4 using macOS hardware encoder (h264_videotoolbox).
set -e
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ffmpeg -y -framerate 24 -i "$ROOT/frames/frame_%04d.png" \
  -c:v h264_videotoolbox -b:v 12M -pix_fmt yuv420p \
  "$ROOT/output/global_ocean_chlorophyll.mp4"
echo "wrote $ROOT/output/global_ocean_chlorophyll.mp4"
