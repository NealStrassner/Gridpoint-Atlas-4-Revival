GRIDPOINT ATLAS 4 - REVIVAL   version 1.0   (complete, self-contained program)
==============================================================================

This whole folder is the program. Copy it to a USB stick and run it on
Windows, macOS, or Linux.

TO RUN
------
  Windows :  double-click   Start - Windows.cmd
  Mac     :  double-click   Start - Mac.command
  Linux   :  open a terminal in this folder and type:   bash "Start - Linux.sh"
  A program window opens. That's it.

FIRST RUN TAKES A FEW MINUTES (one time only)
---------------------------------------------
  The map data is 2.6 GB, so it ships as a split archive
  (program\Modern-Rebuild\original-files\map-libraries.zip.001 ... .007)
  to keep every file under the 100 MB limit file sharing sites allow.

  The FIRST time you run the launcher it automatically:
     1. joins the .001/.002/... parts back together,
     2. unpacks them into  program\Modern-Rebuild\original-files\map-libraries\,
     3. checks every one of the 543 files against a CRC list, and
     4. only if all 543 verify, deletes the archive to give you ~1.2 GB back.

  The first run needs about 4 GB of free disk space. When it is done the
  folder takes a little under 3 GB.

  Leave the black console window open while it works. Every run after that
  starts straight into the program - it detects the maps and skips all of this.

  If anything fails it tells you and deletes NOTHING, so you can just run the
  launcher again. (The calculation tools work regardless; only the map window
  needs the map data.)

WHAT EACH PLATFORM NEEDS
------------------------
  Windows - NOTHING to install. A private copy of Python is bundled in the
            "program\python-embed" folder, so it runs on a bare PC. Windows may show
            a blue "Windows protected your PC" box the first time (because the
            file is new/unsigned) - click "More info" then "Run anyway".

  Mac / Linux - needs Python 3.9 or newer on the machine. If it is missing,
            the start file says so and shows how to install it (on a Mac it opens
            the python.org download page). The bundled Windows Python is not
            used on Mac/Linux.

  Mac, the first time:
            * If the Mac says the file "can't be opened because it is from an
              unidentified developer": right-click "Start - Mac.command", choose
              Open, then Open again.
            * If the Mac says you "do not have permission" to open it: open the
              Terminal app, type   chmod +x   followed by a space, drag
              "Start - Mac.command" into the Terminal window, and press Return.
              Then double-click it again.

  Linux:    the   bash "Start - Linux.sh"   command above works without changing
            any file settings.

  Mac and Linux have not yet been tried on a real Mac or Linux computer. The
  program was tested on Windows running in its Mac/Linux mode: every calculation
  gave exactly the same results as on Windows, and every window opened without
  errors. On Mac/Linux a few things Windows itself draws on a PC (message boxes,
  table text, map labels) are drawn by the browser instead, so they look very
  slightly different, and the font lists show the common fonts rather than every
  installed font.

FULL-RESOLUTION MAPS
--------------------
  The maps are drawn from Bruce Cathie's ORIGINAL ESRI shapefiles at full
  accuracy - zoom in and you see real GIS detail (every county, river, road),
  not a simplified version. The program loads just the area you are looking
  at, so it stays fast even though the full map data is ~2.6 GB.

HOW THIS REVIVAL DIFFERS FROM THE ORIGINAL
------------------------------------------
The calculations match Bruce Cathie's original program to every digit, except
where the original was wrong (listed under FIXED below). Checked against the
running original program on 2 December 2026 - for example Sun Position 98 of 98
random dates, Earth to Grid conversions 800 of 800, the All Latitudes table 1549
of 1549 values, Earth Metrics 140 of 140. A few things are intentionally
different:

  EXTENDED (does more than the original):
   * Sun Position - spans YEARS 1740 to 2119. The original's Year box stopped at
     2025 and could not compute the Sun for 2026 and later. This revival computes
     the Sun from 1740 through 2119. For years up to 2025 the results are identical
     to the original (except the January/February fix under FIXED below). The original's own ephemeris files (1920-2040) are unchanged;
     this revival ADDS the standard JPL DE405 coefficient blocks before 1920 and
     after 2040, converted to the program's exact file format - a conversion verified
     by reproducing existing original files byte-for-byte. DE405 is JPL's own
     ephemeris (valid 1600-2200), so every result is exact, not extrapolated.
   * Runs on Windows, Mac, and Linux (Mac and Linux not yet tried on a real
     machine - see "WHAT EACH PLATFORM NEEDS"). The original was Windows-only.
   * No dongle. The original needed a USB hardware key; this revival needs none.
   * Latitude Discovery - clearer "out of range" message. If you enter a value the
     selected harmonic never reaches between latitude 0 and 90 degrees, the original
     shows "The value you have entered is not within the range of values from 0 to 90
     degrees for this harmonic" - which is confusing, because the "0 to 90" is the
     LATITUDE, not the number you type. This revival shows that SAME message and adds
     one extra line naming the actual valid range for the harmonic you picked, e.g.
     "For this harmonic, enter a value between 143152.908 and 143909.065." That added
     line is the ONLY difference; the range check itself and every computed result
     are identical to the original. (So if you compare side by side, expect our
     warning box to have one extra help line - it is intentional, not a mismatch.)

  FIXED (errors in the original's results - each one shown on the original itself):
   * Sun Position, January and February: the original gave January 1 the same
     date number as December 30, and February 1 the same as January 31, then
     jumped 4 days to March 1 - so the Sun for those two months was computed for
     the wrong day. This revival uses the correct date. March to December are
     identical to the original.
   * Great Circle Distance, bearings: Bearing 1 is the compass direction you
     set off in. For any trip heading west, the original gave the opposite
     direction. Example: New York to Los Angeles - the original said 93.7
     degrees, which points east, away from Los Angeles. The right answer is
     273.7 degrees, which points west. Bearing 2 was sometimes reversed or
     mirrored too.
     This revival shows the true bearings. Distances, Chord, Difference and Sum
     are unchanged.
   * Great Circle Distance, two points whose longitudes add up to 180 on the
     same side (e.g. 100 E and 80 E): the original treated them as opposite sides
     of the globe and showed a distance over the pole (110 degrees instead of
     19.1). This revival takes that shortcut only when the points really are on
     opposite sides.
   * Second Coordinate: about 1 trip in 4 starting in the southern hemisphere,
     some trips longer than 90 degrees, and trips due north or south across a
     pole landed in the wrong place (even a latitude of 101 degrees), and Bearing
     2 was sometimes mirrored. This revival lands where the distance and bearing
     lead, checked with the program's own Great Circle.
   Wherever the original's result was already right, this revival shows exactly
   the same digits.

  FIXED (display-only errors in the original - NOT math errors):
   * "Table of Conversions", row B: the original PRINTS the wrong number in that
     one table label. The number it displays (32.0879...) is NOT the value it
     actually used - behind the scenes the original's math used the CORRECT
     factor (39.37007874015748) and every computed result was right. Only the
     printed label in that one table was wrong. This revival corrects the
     displayed label (with a note); the math behind the scenes is unchanged and
     still matches the original exactly.
   * Grid Polar Squares, lines A and B: the original leaves its tab settings
     for those two lines unset, so "Geographic Pole" and "Grid Pole" are
     sometimes printed off the edge of the window (two paints of the same
     window in a row were caught doing both). This revival always shows them.

  SAME PURPOSE, MODERN MECHANISM:
   * Google Earth: like the original, "View Overlay in Google Earth" writes the
     overlay's KML file (into the program\Projects folder) and opens it in Google Earth
     when it is installed.
   * The three tour videos are re-encoded to modern MP4 (narration intact) from
     the original's Flash video.
   * Saving your work: like the original, File > Save / Save As / Open / Delete
     work on the original's own project files in the program\Projects folder - the
     binary ".prj" (NOT the GIS projection kind; the original reused the
     extension) plus its L<n>/P<n> shapefiles for lines and polygons and the
     <name>_1/_2.kml Google Earth files.
     "Open from File" opens original Gridpoint Atlas projects: pick the .prj
     together with its L<n>/P<n> .shp/.shx/.dbf files. It also still opens the
     revival's earlier .json project files.
   * Standard map exports: when you export the World Grid as shapefiles, this
     revival writes them in standard ESRI format (.shp/.shx/.dbf) WITH a proper
     WGS84 projection ".prj" sidecar - so the exports open correctly in QGIS,
     ArcGIS, Google Earth, and other GIS software.

  MAP-WINDOW TOOLBAR:
   * The map toolbar icons are the ORIGINAL Gridpoint Atlas 4 icons, and the six
     sections (File, Management, Navigation, Overlay, Drawing, Google Earth) match
     the original's buttons, order and tooltips. Each section can be DRAGGED by its
     grip (the raised bar on its left) to rearrange the toolbar; the layout is
     remembered between runs.
   * "View Overlay in Google Earth" writes a KML file - this is exactly what the
     original did (the original exported .kml only, never .kmz).
   * One EXTRA button the original did not have: "Clear all drawings" (the last
     button in the Drawing section) - a revival convenience that erases every
     drawing you've placed on the map in one click.

MANUAL & HELP
-------------
  * In the program: the Help menu opens the original program's full built-in
    help pages (the same help that shipped with Grid Point Atlas 4).
  * The complete original manual is inside the program - Help > Contents
    reproduces every page of Bruce Cathie's manual as clickable topics (same
    content, better to navigate).

WHAT'S IN THIS FOLDER
---------------------
  Start - Windows.cmd           - starts the program on Windows (double-click)
  Start - Mac.command           - starts the program on a Mac (double-click)
  Start - Linux.sh              - starts the program on Linux
  LICENSE.txt                   - terms of use (free for non-commercial use)
  NOTICE.txt                    - credits & third-party component licences
  program\                      - the program's working parts (nothing in here
                                  needs to be opened by hand):
    python-embed\               - bundled Python for Windows (Mac/Linux use their own)
    Modern-Rebuild\             - the program + math engine + the map shapefiles
                                  (original-files\map-libraries = the real maps)
    Modern-Rebuild\fonts\       - bundled W95FA font (open-licence MS Sans Serif
                                  look-alike, used on Mac/Linux) + its OFL licence
    analysis\                   - helper files the math engine uses
    SALVAGE\Ephemeris-DE405\    - Sun-position data (covers years 1740-2119)
    Projects\                   - your saved maps and Google Earth files

The calculations (Earth Metrics, Great Circle, Grid, Sun Position, etc.)
match Bruce Cathie's original program to every digit, except the fixes listed
under FIXED above - verified end-to-end against the original.

Version 1.0 - verified on 2026-12-02.
