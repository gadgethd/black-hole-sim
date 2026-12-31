#!/bin/sh
set -eu
source_png=$1
target=$2
iconset="${target%.icns}.iconset"
mkdir -p "$iconset"
for points in 16 32 128 256 512; do
    sips -z "$points" "$points" "$source_png" --out "$iconset/icon_${points}x${points}.png" >/dev/null
    pixels=$((2 * points))
    sips -z "$pixels" "$pixels" "$source_png" --out "$iconset/icon_${points}x${points}@2x.png" >/dev/null
done
iconutil -c icns "$iconset" -o "$target"
