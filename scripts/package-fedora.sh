#!/usr/bin/env bash
# Package an existing release build. Supply a separate build tree per backend.
set -euo pipefail
if [[ $# -ne 2 || ! -f "$1/CMakeCache.txt" ]]; then
    printf 'Usage: %s BUILD_DIR ARCHIVE.tar.gz\n' "$0" >&2
    exit 1
fi
root=$(dirname "$(dirname "$(realpath "$0")")")
build=$(realpath "$1")
archive=$(realpath -m "$2")
if [[ -e "$archive" ]]; then
    printf 'Choose a fresh archive path.\n' >&2
    exit 1
fi
timestamp=${SOURCE_DATE_EPOCH:-$(git -C "$root" show -s --format=%ct HEAD 2>/dev/null || date +%s)}
stage=$(mktemp -d)
trap 'rm -r -- "$stage"' EXIT
cmake --build "$build" --config Release --parallel 6
ctest --test-dir "$build" -C Release --output-on-failure
cmake --install "$build" --config Release --prefix "$stage/Umbra" --strip
cmake "-DEXE=$stage/Umbra/umbra" "-DDATA=$stage/Umbra" "-DIMAGE=$stage/check/frame.png" -P "$root/cmake/Verify.cmake"
mkdir -p "$(dirname "$archive")"
tar --owner=0 --group=0 --numeric-owner --sort=name --mtime="@$timestamp" \
    --format=gnu -czf "$archive" -C "$stage" Umbra
sha256sum "$archive"
