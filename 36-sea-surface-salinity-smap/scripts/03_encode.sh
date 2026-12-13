#!/usr/bin/env bash
# Encode the rendered frames into an MP4 with Apple's hardware H.264 encoder.
set -e
cd "$(dirname "$0")/.."
ffmpeg -y -framerate 24 -i frames/frame_%04d.png \
  -c:v h264_videotoolbox -b:v 12M -pix_fmt yuv420p \
  output/global_sea_surface_salinity.mp4
echo "wrote output/global_sea_surface_salinity.mp4"
