@echo off
title Gridpoint Atlas 4 - Revival
set HERE=%~dp0
set APP=%HERE%program\

rem ---- Python: the copy bundled in program\python-embed (nothing to install); else an installed Python 3
set PY=
if exist "%APP%python-embed\python.exe" set PY="%APP%python-embed\python.exe"
if not defined PY (
  where python >nul 2>nul && set PY=python
)
if not defined PY (
  where py >nul 2>nul && set PY=py -3
)
if not defined PY (
  echo.
  echo Gridpoint Atlas needs Python 3, and the copy that comes with it is missing.
  echo The Python download page is opening in your web browser:
  echo     https://www.python.org/downloads/windows/
  echo Install Python 3, then double-click "Start - Windows.cmd" again.
  echo.
  start "" "https://www.python.org/downloads/windows/"
  pause
  exit /b 1
)

rem ---- FIRST RUN ONLY: unpack + CRC-verify the map data, then delete the archive
rem The map shapefiles ship as map-libraries.zip.001/.002/... so no single file exceeds the
rem 100 MB GitHub limit. This does nothing on later runs. The program never touches the archive.
if exist "%APP%setup_maps.py" (
  %PY% "%APP%setup_maps.py"
  if errorlevel 1 (
    echo.
    echo Map setup did not finish - see the messages above.
    echo The calculation tools still work; the map window stays empty until this succeeds.
    echo.
    pause
  )
)

rem ---- Start the program
%PY% "%APP%Modern-Rebuild\gpa_engine.py"
pause
