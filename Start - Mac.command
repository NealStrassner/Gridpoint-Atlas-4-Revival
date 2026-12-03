#!/bin/bash
# Gridpoint Atlas 4 - Revival  (macOS launcher)
DIR="$(cd "$(dirname "$0")" && pwd)"
APP="$DIR/program"

# Needs Python 3.9 or newer. Newer macOS has a placeholder "python3" that only offers to install
# Apple's developer tools; it is not run unless those tools are actually present.
PY="$(command -v python3)"
if [ "$PY" = "/usr/bin/python3" ] && ! xcode-select -p >/dev/null 2>&1; then PY=""; fi
if [ -z "$PY" ] || ! "$PY" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)' >/dev/null 2>&1; then
  echo
  echo "Gridpoint Atlas needs Python 3.9 or newer, and this Mac does not have it."
  echo
  echo "  1. The Python download page is opening in your web browser:"
  echo "        https://www.python.org/downloads/macos/"
  echo "  2. Download and install Python 3."
  echo "  3. Double-click \"Start - Mac.command\" again."
  echo
  open "https://www.python.org/downloads/macos/" >/dev/null 2>&1
  echo "Press any key to close this window."; read -n1; exit 1
fi

# FIRST RUN ONLY: unpack + CRC-verify the map data, then delete the archive.
# The map shapefiles ship as map-libraries.zip.001/.002/... so no single file exceeds the 100 MB
# GitHub limit. Does nothing on later runs. The program itself never touches the archive.
if [ -f "$APP/setup_maps.py" ]; then
  "$PY" "$APP/setup_maps.py" || {
    echo
    echo "Map setup did not finish - see the messages above."
    echo "The calculation tools still work; the map window stays empty until this succeeds."
    echo "Press any key to continue anyway."; read -n1
  }
fi

cd "$APP/Modern-Rebuild" || exit 1
"$PY" gpa_engine.py
