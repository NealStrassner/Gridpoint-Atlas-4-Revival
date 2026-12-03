#!/usr/bin/env python3
"""
Grid Point Atlas 4 - Revival :: FIRST-RUN MAP SETUP
===================================================
The map data (Bruce Cathie's original ESRI shapefiles, 2.6 GB) ships as a split zip so every file
stays under the 100 MB limit GitHub allows. This script is run by the LAUNCHER, not by the program:

    1. if Modern-Rebuild/original-files/map-libraries/ already exists  -> nothing to do, exit
    2. otherwise join  map-libraries.zip.001 .002 ...  into one archive
    3. extract it (rejecting any unsafe member path)
    4. verify every extracted file against map-libraries.crc (size + CRC32)
    5. on success, delete the .zip parts and the joined archive to reclaim ~600 MB
       (on failure, leave everything in place and report - nothing is deleted)

Safe to re-run: it exits immediately once the maps are in place.
The program itself never touches any of this.
"""
import os, sys, zipfile, zlib, shutil

HERE  = os.path.dirname(os.path.abspath(__file__))
BASE  = os.path.join(HERE, "Modern-Rebuild", "original-files")
MAPS  = os.path.join(BASE, "map-libraries")
JOIN  = os.path.join(BASE, "map-libraries.zip")
MAN   = os.path.join(BASE, "map-libraries.crc")

def say(m): print(m, flush=True)

def parts_list():
    if not os.path.isdir(BASE): return []
    return sorted(os.path.join(BASE, f) for f in os.listdir(BASE)
                  if f.startswith("map-libraries.zip.") and f.split(".")[-1].isdigit())

def already_installed():
    """Maps are considered installed when the folder holds the expected 181 .shp files."""
    if not os.path.isdir(MAPS): return False
    n = sum(1 for dp, _, fs in os.walk(MAPS) for f in fs if f.lower().endswith(".shp"))
    return n >= 181

def main():
    if already_installed():
        return 0                                   # normal case after first run: silent no-op

    parts = parts_list()
    if not parts:
        if os.path.isdir(MAPS):
            say("[maps] WARNING: map-libraries/ exists but looks incomplete, and no .zip parts were")
            say("       found to rebuild it. The calculations will work; the map window will be empty.")
        else:
            say("[maps] ERROR: no map data and no map-libraries.zip.001 parts found in")
            say("       " + BASE)
            say("       Re-download the project - the .zip parts must be included.")
        return 1

    say("")
    say("=" * 68)
    say(" FIRST-RUN SETUP - unpacking the map data (about 2.6 GB)")
    say(" This happens ONCE. It takes a few minutes. Please leave this window open.")
    say("=" * 68)

    # ---- 1. join the parts ------------------------------------------------------------------
    total = sum(os.path.getsize(p) for p in parts)
    say("[1/4] Joining %d parts (%.0f MB) ..." % (len(parts), total / 1048576))
    try:
        with open(JOIN, "wb") as out:
            for i, p in enumerate(parts, 1):
                with open(p, "rb") as f:
                    shutil.copyfileobj(f, out, 1024 * 1024)
                say("      part %d/%d" % (i, len(parts)))
    except OSError as e:
        say("[maps] ERROR joining parts: %s" % e)
        if os.path.exists(JOIN): os.remove(JOIN)
        return 1

    # ---- 2. extract (with path-traversal guard) ---------------------------------------------
    say("[2/4] Extracting ...")
    os.makedirs(MAPS, exist_ok=True)
    try:
        with zipfile.ZipFile(JOIN) as z:
            names = z.namelist()
            root = os.path.realpath(MAPS)
            for n in names:
                dest = os.path.realpath(os.path.join(MAPS, n))
                if not (dest == root or dest.startswith(root + os.sep)):
                    say("[maps] ERROR: archive contains an unsafe path: %r" % n)
                    return 1
            done = 0
            for n in names:
                z.extract(n, MAPS)
                done += 1
                if done % 100 == 0: say("      %d/%d files" % (done, len(names)))
        say("      %d files extracted" % len(names))
    except (zipfile.BadZipFile, OSError) as e:
        say("[maps] ERROR extracting: %s" % e)
        say("       The download may be incomplete or corrupted. Nothing was deleted -")
        say("       re-download the map-libraries.zip.* parts and run the launcher again.")
        return 1

    # ---- 3. verify size + CRC32 of every file ------------------------------------------------
    say("[3/4] Verifying every file (size + CRC32) ...")
    if not os.path.isfile(MAN):
        say("[maps] WARNING: %s is missing, cannot CRC-verify. Keeping the .zip parts." %
            os.path.basename(MAN))
        return 0
    bad, checked = [], 0
    with open(MAN, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"): continue
            name, size, crc = line.rsplit("|", 2)
            p = os.path.join(MAPS, name.replace("/", os.sep))
            if not os.path.isfile(p):
                bad.append((name, "missing")); continue
            if os.path.getsize(p) != int(size):
                bad.append((name, "wrong size")); continue
            c = 0
            with open(p, "rb") as f:
                for blk in iter(lambda: f.read(1 << 20), b""):
                    c = zlib.crc32(blk, c)
            if ("%08x" % (c & 0xFFFFFFFF)) != crc.lower():
                bad.append((name, "CRC mismatch")); continue
            checked += 1
            if checked % 100 == 0: say("      %d files OK" % checked)
    if bad:
        say("[maps] ERROR: %d file(s) failed verification:" % len(bad))
        for n, why in bad[:10]: say("        %-46s %s" % (n, why))
        if len(bad) > 10: say("        ... and %d more" % (len(bad) - 10))
        say("       Nothing was deleted. Delete the map-libraries folder and run the launcher")
        say("       again, or re-download the .zip parts.")
        return 1
    say("      all %d files verified OK" % checked)

    # ---- 4. only now reclaim the space -------------------------------------------------------
    say("[4/4] Removing the archive (frees about %.0f MB) ..." % ((total + os.path.getsize(JOIN)) / 1048576))
    try:
        os.remove(JOIN)
        for p in parts: os.remove(p)
    except OSError as e:
        say("      (could not remove every archive file: %s - harmless, delete them yourself)" % e)
    say("")
    say("Map setup complete. Starting Grid Point Atlas 4 ...")
    say("")
    return 0

if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        say("\n[maps] setup cancelled - nothing was deleted; run the launcher again to retry.")
        sys.exit(1)
