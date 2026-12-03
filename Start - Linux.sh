#!/bin/bash
# Gridpoint Atlas 4 - Revival  (Linux launcher)
DIR="$(cd "$(dirname "$0")" && pwd)"
APP="$DIR/program"

# Needs Python 3.9 or newer.
if ! command -v python3 >/dev/null 2>&1 || ! python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)' >/dev/null 2>&1; then
  echo
  echo "Gridpoint Atlas needs Python 3.9 or newer, and this computer does not have it."
  echo "Install it with the command for your system, then run this launcher again:"
  echo
  echo "  Ubuntu, Debian, Mint:   sudo apt install python3"
  echo "  Fedora:                 sudo dnf install python3"
  echo "  Arch, Manjaro:          sudo pacman -S python"
  echo "  openSUSE:               sudo zypper install python3"
  echo "  Other systems:          https://www.python.org/downloads/"
  echo
  [ -t 0 ] && read -n1 -r -p "Press any key to close."
  exit 1
fi
PY=python3

# FIRST RUN ONLY: unpack + CRC-verify the map data, then delete the archive.
# The map shapefiles ship as map-libraries.zip.001/.002/... so no single file exceeds the 100 MB
# GitHub limit. Does nothing on later runs. The program itself never touches the archive.
if [ -f "$APP/setup_maps.py" ]; then
  "$PY" "$APP/setup_maps.py" || {
    echo
    echo "Map setup did not finish - see the messages above."
    echo "The calculation tools still work; the map window stays empty until this succeeds."
    [ -t 0 ] && read -n1 -r -p "Press any key to continue anyway."
  }
fi

cd "$APP/Modern-Rebuild" || exit 1
"$PY" gpa_engine.py
