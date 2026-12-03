#!/usr/bin/env python3
"""
Gridpoint Atlas 4 - Revival MATH ENGINE  (PORTABLE — pure Python, no .exe / no Windows FPU/CRT calls)
=====================================================================================================
Every theory & utility dialog is reproduced BIT-FOR-BIT by the reverse-engineered portable modules
and runs on any OS (Windows / macOS / Linux).

  earthMetrics / calc / earthToGrid / gridToEarth  -> analysis/portable_engine.py
  greatCircle  (all branches, incl. apex2)           -> analysis/gc_all_branches.py
  secondCoord                                        -> analysis/second_coord_portable.py
  sunPosition  (full DE405 apparent-place)           -> analysis/sun_portable.py

Verified bit-for-bit vs the ORIGINAL program / Bruce's real bytes:
  Earth Metrics 18001/18001 | Calculator all-ops 15000/15000 each | Earth<->Grid 500/500
  Great Circle 399/399 | Second Coordinate 600/600

Run:  python gpa_engine.py   ->  http://127.0.0.1:8790/GridpointAtlas-Modern.html
"""
import json, os, re, sys, webbrowser, threading, time, subprocess, tempfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import unquote

sys.dont_write_bytecode = True   # never write __pycache__/*.pyc — they embed the build machine's file path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis"))
PORT = 8790

# ---------------------------------------------------------------- portable dialog handlers (pure Python)
import portable_engine as _pe          # earth_metrics, earth_to_grid, grid_to_earth, calc_op
import gc_all_branches as _gc          # great_circle (all hemisphere/apex branches, live-exact)
import second_coord_portable as _sc    # second_coordinate
import shp_features as _shp            # full-resolution ESRI shapefile map features (reads original-files/map-libraries)
import mo_gdi as _gdi                  # MapObjects text glyphs and wide pens drawn by Windows GDI itself (Windows only)

def sun_position(inp):
    """Portable Sun (sun_portable.py): his full DE405 apparent-place chain reproduced bit-for-bit — JD,
    ephemeris, nutation, observer, light-time, aberration, precession/nutation rotations. No .exe; verified
    1349/1349 all-6 fields + real-GPA4 anchors vs his real code. Pure Python:
    his non-standard nutation-rate is transcribed in nut_direct.py (bit-identical to his 0x47b570/0x480b90)."""
    import sun_portable as _sr
    d = int(inp["day"]); mo = int(inp["mon"]); y = int(inp["year"])
    H = int(inp.get("hr", 12) or 0); M = int(inp.get("min", 0) or 0); S = float(inp.get("sec", 0) or 0)
    lat = float(inp.get("lat", 0) or 0); lon = float(inp.get("lon", 0) or 0); elev = float(inp.get("elev", 0) or 0)
    ns = (inp.get("ns") or "N").upper()[:1]; ew = (inp.get("ew") or "E").upper()[:1]
    return _sr.sun(d, mo, y, H, M, S, lat, lon, elev, ns, ew)

# ---------------------------------------------------------------- Google Earth file (GPA4 0x45dc00 writes the .kml, 0x453490
# hands it to ShellExecute with the default verb - the computer opens it in Google Earth - then activates "Google Earth")
PROJECTS = os.path.normpath(os.path.join(HERE, "..", "Projects"))
def kml_file(inp):
    name = re.sub(r'[\\/:*?"<>|\x00-\x1f]', "_", str(inp.get("name") or "Untitled.kml")).strip(" .") or "Untitled.kml"
    if not name.lower().endswith(".kml"): name += ".kml"
    os.makedirs(PROJECTS, exist_ok=True)
    path = os.path.join(PROJECTS, name)
    with open(path, "wb") as f:
        f.write(bytes(ord(c) if ord(c) < 256 else 63 for c in str(inp.get("text") or "")))   # CStdioFile text = ANSI bytes
    opened = False
    if inp.get("open"):
        try:
            if sys.platform == "win32": os.startfile(path)
            elif sys.platform == "darwin": subprocess.Popen(["open", path])
            else: subprocess.Popen(["xdg-open", path])
            opened = True
        except Exception:
            opened = False
    return {"path": path, "opened": opened}

# GPA4 project files (0x44d260 writes <folder>\<name>.prj and the L<n> / P<n> line and polygon shapefiles into its data
# folder): list what is there (0x4853c0 picks the first free L<n> / P<n>) and write the files the page made.
def proj_files(inp):
    """GPA4's data folder for projects (here the Projects folder): write / read / remove the page's files; always list what is there.
    Only .prj / .shp / .shx / .dbf / .kml names, never a path."""
    import base64
    os.makedirs(PROJECTS, exist_ok=True)
    ok = lambda n: n and os.path.splitext(n)[1].lower() in (".prj", ".shp", ".shx", ".dbf", ".kml")
    clean = lambda n: re.sub(r'[\\/:*?"<>|\x00-\x1f]', "_", str(n or "")).strip(" .")
    out = {"dir": PROJECTS}
    for f in inp.get("files") or []:
        name = clean(f.get("name"))
        if ok(name):
            with open(os.path.join(PROJECTS, name), "wb") as fh: fh.write(base64.b64decode(f.get("b64") or ""))
    if inp.get("read"):
        got = {}
        for n in inp["read"]:
            name = clean(n); p = os.path.join(PROJECTS, name)
            if ok(name) and os.path.isfile(p):
                with open(p, "rb") as fh: got[name] = base64.b64encode(fh.read()).decode()
        out["files"] = got
    if inp.get("remove"):
        gone = []
        for n in inp["remove"]:
            name = clean(n); p = os.path.join(PROJECTS, name)
            if ok(name) and os.path.isfile(p):
                os.remove(p); gone.append(name)
        out["removed"] = gone
    out["existing"] = sorted(os.listdir(PROJECTS))
    return out

HANDLERS = {
    "earthMetrics": _pe.earth_metrics,
    "greatCircle":  _gc.great_circle,
    "secondCoord":  _sc.second_coordinate,
    "earthToGrid":  _pe.earth_to_grid,
    "gridToEarth":  _pe.grid_to_earth,
    "calc":         _pe.calc_op,
    "sunPosition":  sun_position,
    "features":     _shp.features,   # full-resolution map features from the original .shp
    "glyphs":       _gdi.glyphs,     # TextSymbol glyph bitmaps (GetGlyphOutline GGO_BITMAP at the reference font)
    "widelines":    _gdi.widelines,  # pens wider than 1 px (CreatePen + Polyline)
    "flash":        _gdi.flash,      # Map.FlashShape (R2_NOT polygon / 5 px line / ellipse)
    "rubber":       _gdi.rubber,     # TrackCircle rubber band (R2_NOTXORPEN ellipse outline)
    "x87trig":      _gdi.x87trig,    # this CPU's FSIN / FCOS register values (overlay generator 0x4301e0)
    "identify":     _shp.identify,   # Identify a Feature: first record per layer within the click tolerance
    "find":         _shp.find,       # Find a Feature: (field Like '%text%') over the whole layer
    "uitext":       _gdi.uitext,     # legend tree labels drawn by Windows with the tree font (DEFAULT_GUI_FONT)
    "panetext":     _gdi.panetext,   # harmonic panes: TabbedTextOutA in SYSTEM_FONT, as GPA4 paints them
    "sysicon":      _gdi.sysicon,    # message-box icon drawn by Windows (LoadIcon + DrawIconEx)
    "ttfonts":      _gdi.ttfonts,    # the TrueType font list of the Text Label / Label Grid / Annotate dialogs, as Windows enumerates it
    "projfiles":    proj_files,      # GPA4 project files (.prj + L/P shapefiles) in Projects\
    "kmlfile":      kml_file,        # write a World Grid .kml into Projects\ and (View Overlay in Google Earth) open it
    "shape":        _shp.shape,      # one record's geometry (Move To/Highlight flash)
}

# ---------------------------------------------------------------- HTTP server (serves the page + /calc)
class H(BaseHTTPRequestHandler):
    def log_message(self, *a): pass
    def _send(self, code, body, ctype="application/json", head_only=False):
        self.send_response(code); self.send_header("Content-Type", ctype)
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Content-Length", str(len(body))); self.end_headers()
        if not head_only: self.wfile.write(body)   # HEAD must not carry a body (RFC 9110 9.3.2)
    def do_POST(self):
        if self.path.rstrip("/") != "/calc": return self._send(404, b"{}")
        n = int(self.headers.get("Content-Length", 0))
        try:
            req = json.loads(self.rfile.read(n) or b"{}")
            fn = HANDLERS.get(req.get("dialog"))
            org = self.headers.get("Origin")
            if req.get("dialog") in ("kmlfile", "projfiles") and org and org not in ("http://127.0.0.1:%d" % PORT, "http://localhost:%d" % PORT):
                fn = None
            out = fn(req.get("inputs", {})) if fn else {"error": "unknown dialog"}
        except Exception as e:
            out = {"error": str(e)}
        body = json.dumps(out).encode()
        # gzip large payloads (map features can be many MB); tiny calc results go raw
        if len(body) > 4096 and "gzip" in self.headers.get("Accept-Encoding", ""):
            try:
                import gzip as _gz
                gzb = _gz.compress(body, 5)
                self.send_response(200); self.send_header("Content-Type", "application/json")
                self.send_header("Access-Control-Allow-Origin", "*")
                self.send_header("Content-Encoding", "gzip")
                self.send_header("Content-Length", str(len(gzb))); self.end_headers()
                mv = memoryview(gzb)
                for i in range(0, len(mv), 1 << 18):
                    self.wfile.write(mv[i:i + (1 << 18)])
            except (BrokenPipeError, ConnectionResetError):
                pass
        else:
            self._send(200, body)
    def do_HEAD(self): self._serve_static(head_only=True)
    def do_GET(self):  self._serve_static(head_only=False)
    def _serve_static(self, head_only=False):
        rel = unquote(self.path.split("?", 1)[0]).lstrip("/") or "GridpointAtlas-Modern.html"
        path = os.path.normpath(os.path.join(HERE, rel))
        # Real ancestor check (CWE-22): a bare startswith(HERE) would also admit a SIBLING dir whose name
        # merely begins with HERE's basename (e.g. "Modern-Rebuild - Copy", "Modern-Rebuild.bak"). Require
        # that `path` is HERE itself or lives strictly under HERE + os.sep.
        if not (path == HERE or path.startswith(HERE + os.sep)) or not os.path.isfile(path):
            return self._send(404, b"not found", "text/plain", head_only)
        ext = os.path.splitext(path)[1].lower()
        ctype = {".html": "text/html; charset=utf-8", ".js": "application/javascript; charset=utf-8",
                 ".json": "application/json; charset=utf-8", ".css": "text/css; charset=utf-8",
                 ".mp4": "video/mp4", ".webm": "video/webm", ".woff2": "font/woff2"}.get(ext, "application/octet-stream")
        # Serve robustly for the big map data. Two Windows gotchas this handles:
        #  (1) a single wfile.write() of a large body resets the socket -> write in chunks;
        #  (2) large text files (22 MB map themes) get reset in transit (AV web-shield / socket
        #      limits) -> gzip text responses so ~22 MB goes over the wire as ~5 MB. The browser
        #      transparently decompresses (Content-Encoding: gzip); .mp4 is already compressed.
        # HTTP Range (RFC 7233) is honoured for non-gzipped files so the <video> tour clips can SEEK
        # (drag the scrub bar). Without 206/Accept-Ranges the browser can't fetch bytes from the middle,
        # so seeking silently restarts from 0 — which is exactly what happened before this was added.
        try:
            fsize = os.path.getsize(path)
            rangehdr = self.headers.get("Range")
            # gzip only for text types, and never together with a Range request (keep byte offsets exact)
            if ext in (".js", ".json", ".html", ".css") and "gzip" in self.headers.get("Accept-Encoding", "") and not rangehdr:
                with open(path, "rb") as f: data = f.read()
                import gzip as _gz
                data = _gz.compress(data, 5)
                self.send_response(200); self.send_header("Content-Type", ctype)
                self.send_header("Access-Control-Allow-Origin", "*")
                self.send_header("Content-Encoding", "gzip")
                self.send_header("Content-Length", str(len(data))); self.end_headers()
                if not head_only:
                    mv = memoryview(data)
                    for i in range(0, len(mv), 1 << 18): self.wfile.write(mv[i:i + (1 << 18)])
                return
            start, end, is_range = 0, fsize - 1, False
            m = re.match(r"bytes=(\d*)-(\d*)\s*$", rangehdr.strip()) if rangehdr else None
            if m and (m.group(1) or m.group(2)):
                if m.group(1) == "":                                   # bytes=-N  -> final N bytes
                    start, end = max(0, fsize - int(m.group(2))), fsize - 1
                else:                                                  # bytes=N-  or  bytes=N-M
                    start = int(m.group(1))
                    end = min(int(m.group(2)), fsize - 1) if m.group(2) else fsize - 1
                if start > end or start >= fsize:                      # unsatisfiable
                    self.send_response(416); self.send_header("Content-Range", "bytes */%d" % fsize)
                    self.send_header("Access-Control-Allow-Origin", "*"); self.send_header("Content-Length", "0")
                    self.end_headers(); return
                is_range = True
            length = end - start + 1
            self.send_response(206 if is_range else 200)
            self.send_header("Content-Type", ctype)
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Accept-Ranges", "bytes")
            if is_range: self.send_header("Content-Range", "bytes %d-%d/%d" % (start, end, fsize))
            self.send_header("Content-Length", str(length)); self.end_headers()
            if head_only: return
            with open(path, "rb") as f:
                f.seek(start); remaining = length
                while remaining > 0:
                    chunk = f.read(min(1 << 18, remaining))   # 256 KB chunks, streamed (no full-file RAM load)
                    if not chunk: break
                    self.wfile.write(chunk); remaining -= len(chunk)
        except (BrokenPipeError, ConnectionResetError):
            pass

def _open_app_window(url):
    """Open the page as a chromeless native-looking window (Chrome/Edge --app) on Windows, macOS OR Linux;
    falls back to a normal browser tab if no Chromium-family browser is found."""
    import shutil
    if sys.platform.startswith("win"):
        cands = [r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
                 r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
                 r"C:\Program Files\Google\Chrome\Application\chrome.exe",
                 r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe"]
    elif sys.platform == "darwin":                      # macOS
        cands = ["/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                 "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
                 "/Applications/Chromium.app/Contents/MacOS/Chromium",
                 "/Applications/Brave Browser.app/Contents/MacOS/Brave Browser"]
    else:                                               # Linux / other Unix (look on PATH)
        cands = [shutil.which(c) for c in ("google-chrome", "google-chrome-stable", "chromium",
                                           "chromium-browser", "microsoft-edge", "brave-browser")]
    for exe in cands:
        if exe and os.path.isfile(exe):
            udd = os.path.join(tempfile.gettempdir(), "gpa4_appwin")
            try:
                return subprocess.Popen([exe, "--app=" + url, "--window-size=1120,840",
                                         "--user-data-dir=" + udd, "--no-first-run", "--no-default-browser-check"])
            except Exception:
                break
    webbrowser.open(url)
    return None

def main():
    srv = ThreadingHTTPServer(("127.0.0.1", PORT), H)
    url = "http://127.0.0.1:%d/GridpointAtlas-Modern.html" % PORT
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    print("Gridpoint Atlas 4 engine (PORTABLE) running ->", url)
    print("Dialogs:", ", ".join(HANDLERS))
    if "--no-browser" in sys.argv:
        try:
            while True: time.sleep(3600)
        except KeyboardInterrupt: pass
        return
    proc = _open_app_window(url)
    if proc is not None:
        proc.wait()
    else:
        try:
            while True: time.sleep(3600)
        except KeyboardInterrupt: pass
    srv.shutdown()

if __name__ == "__main__":
    main()
