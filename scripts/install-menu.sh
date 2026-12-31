#!/usr/bin/env bash
# Create a freedesktop.org menu entry for this particular installation.
# This step is optional and writes only to the current user's data directory.
set -euo pipefail
base=$(dirname "$(realpath "$0")")
if [[ -x "$base/umbra" && -d "$base/assets" ]]; then
    exe=$base/umbra
else
    base=$(dirname "$base")
    exe=$base/bin/umbra
fi
if [[ ! -x "$exe" || ! -f "$base/assets/umbra.svg" ]]; then
    printf 'Build Umbra first, then rerun this script.\n' >&2
    exit 1
fi
data=${XDG_DATA_HOME:-$HOME/.local/share}
app=app.umbra.black-hole-sim
desktop=$data/applications/$app.desktop
icon=$data/icons/hicolor/scalable/apps/$app.svg
if [[ -f "$desktop" ]] && ! grep -Fqx 'X-Umbra-Launcher=true' "$desktop"; then
    printf 'A different application already uses this desktop identifier.\n' >&2
    exit 1
fi
# A stable executable path also works with desktop shells that split
# the command at spaces to determine the application's identity.
link=$data/$app/umbra
if [[ -e "$link" && ! -L "$link" ]]; then
    printf 'A file is already present at the launcher location.\n' >&2
    exit 1
fi
mkdir -p "$(dirname "$link")"
ln -sfn -- "$exe" "$link"
if [[ "$link" =~ ^[a-zA-Z0-9_./+-]+$ ]]; then
    arg=$link
else
    quoted=$(printf '%s' "$link" | sed -e 's/\\/\\\\\\\\/g' -e 's/["$`]/\\\\&/g' -e 's/%/%%/g')
    arg='"'"$quoted"'"'
fi
install -Dm644 "$base/assets/umbra.svg" "$icon"
mkdir -p "$(dirname "$desktop")"
cat > "$desktop" <<END
[Desktop Entry]
Type=Application
Name=Umbra
GenericName=Black Hole Simulator
Comment=Trace light and explore black holes in curved spacetime
Exec=$arg
Icon=$app
Terminal=false
StartupNotify=true
Categories=Science;Astronomy;Physics;
Keywords=Black hole;Kerr;Schwarzschild;Relativity;Simulation;
Actions=Fall;Lab;Echoes;Window;
X-Umbra-Launcher=true

[Desktop Action Fall]
Name=Compare two views of free fall
Exec=$arg --compare

[Desktop Action Lab]
Name=Open Science Lab
Exec=$arg --lab ray

[Desktop Action Echoes]
Name=Trace an orbiting hot spot
Exec=$arg --lab echo --paused

[Desktop Action Window]
Name=Open in a window
Exec=$arg --windowed
END
chmod 644 "$desktop"
if command -v desktop-file-validate >/dev/null; then
    desktop-file-validate "$desktop"
fi
if command -v update-desktop-database >/dev/null; then
    update-desktop-database "$data/applications"
fi
printf 'Umbra is available in the application menu. Rerun after moving the app.\n'
