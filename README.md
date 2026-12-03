<p align="center"><img src="art/banner.png" alt="Gridpoint Atlas 4 Revival Edition: Bruce Cathie's World Grid on the globe"></p>

# Gridpoint Atlas 4 — Revival Edition

Gridpoint Atlas 4 is Bruce Cathie's harmonic world-grid program: calculators for his harmonic
and World Grid mathematics, and a world map that draws his grid lines over real map data and sends
them to Google Earth. The original ran only on Windows and needed a USB hardware key to start.

This Revival runs it again on Windows, Mac and Linux, with no key. Every calculation gives the same
digits as the original program, except where the original was wrong (listed
[below](#how-it-differs-from-the-original)). It is free.

**[See the proof](proof/Original-vs-Revival.html):** every calculation window opened in the real
Gridpoint Atlas 4.0 and in the Revival with the same inputs, side by side (168 screenshots), plus
the grid lines in Google Earth at 18 sites from the worldgrid.net posts. To view it, open the link,
press the download button at the top right of the file, and open the downloaded file in your web
browser.

## Download and run

1. Download **[Gridpoint-Atlas-4-Revival-1.0.zip](../../releases/latest/download/Gridpoint-Atlas-4-Revival-1.0.zip)**
   (about 690 MB, maps included) from the [Releases](../../releases) page, and unzip it.
2. Start it:
   - **Windows:** double-click `Start - Windows.cmd`
   - **Mac:** double-click `Start - Mac.command`
   - **Linux:** open a terminal in the folder and type `bash "Start - Linux.sh"`

The first start unpacks the map data once and checks every one of its 543 files. It takes a few
minutes and needs about 4 GB of free disk space. Afterwards the program takes a little under 3 GB,
and every later start opens straight away.

Windows may show "Windows protected your PC" the first time (the file is new and not code-signed):
choose **More info → Run anyway**.

`README - HOW TO RUN.txt` in the download has the full details.

## What each computer needs

| | |
|---|---|
| Windows | Nothing to install. A private copy of Python comes with it. |
| Mac and Linux | Python 3.9 or newer. If it is missing, the start file says so and shows where to get it. |

On a Mac, the first time: if it says the file is from an unidentified developer, right-click
`Start - Mac.command`, choose **Open**, then **Open** again.

Mac and Linux have been tested on Windows running the program's Mac/Linux mode, with every
calculation identical to Windows, and are still to be tried on a real Mac and Linux computer.

## What it does

- **Calculations** (Utilities and Theory menus): Calculator, Great Circle Distance, Second
  Coordinate, Measurement and Harmonic Conversion, Earth Metrics, Latitude Discovery, the Harmonic
  Tables (Gravity to Light, Magnetic Field to Gravity, All Latitudes, Table of Conversions),
  Earth ↔ Grid coordinates, Sun Position, Speed of Light, Gravity and Light, Grid Polar Squares,
  Mass Harmonic and Equations 1 to 3.
- **Maps** at full detail, read straight from the original program's map files: 179 layers over
  five map libraries (coastlines, borders, rivers, roads, railways, towns and more, and the full
  US set down to counties).
- **The World Grid** drawn over the map at the chosen resolution, with labelled grid points and
  their coordinate lists.
- **Google Earth:** sends the grid to Google Earth as a KML file. Grids also export as standard
  shapefiles for QGIS, ArcGIS and other GIS programs.
- **Drawing tools,** saved projects (the original's own project files open too), the original's
  full help, the complete manual, and its three video tours.

## How it differs from the original

**Does more:**

- Sun Position covers the years 1740 to 2119 (the original stopped at 2025), from JPL's DE405
  ephemeris in the original's own file format.
- Runs on Windows, Mac and Linux, with no hardware key.
- Latitude Discovery adds one line naming the valid range when a value is out of range.

**Fixes errors in the original's results:**

- Sun Position in January and February used the wrong day.
- Great Circle Distance gave the opposite direction for every westward trip (New York to Los
  Angeles: 93.7°, which points east; the right answer is 273.7°).
- Great Circle Distance sent two points whose longitudes add up to 180 on the same side over the
  pole.
- Second Coordinate landed in the wrong place for some southern, long and pole-crossing trips.

Wherever the original's result was right, the Revival shows exactly the same digits.

## Credits and license

Gridpoint Atlas® 4.0 © 1993–2011 Quark Enterprises Ltd. & Wavepoint® Studios, created by Bruce L.
Cathie (1930–2013). Its manual, help pages and icons are included for preservation; see
`NOTICE.txt` for every credit, including the public-domain map data, Python and the W95FA font.

The Revival work © 2026 Neal Strassner, free for non-commercial use: see `LICENSE.txt`.
