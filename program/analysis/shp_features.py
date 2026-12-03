#!/usr/bin/env python3
"""
FULL-RESOLUTION shapefile feature reader for the Gridpoint Atlas 4 revival map.
================================================================================
Pure stdlib (struct + mmap) — no pyshp/gdal, so it bundles anywhere Python runs.

Reads the ORIGINAL ESRI .shp files (Modern-Rebuild/original-files/map-libraries)
at FULL float64 precision — NO decimation, NO 3-decimal rounding, NO feature caps,
NO min-extent dropping (all the things convert_all_layers.py did to make theme_*.js).

Serves them to the browser in the exact shape drawThemeLayers() consumes:
  line/poly  ->  feats = [ part, part, ... ]  where part = [[lon,lat],[lon,lat],...]
  point      ->  feats = [ [lon,lat] or [lon,lat,name], ... ]   (flat)

PERFORMANCE: on first touch a file is memory-mapped and a per-record index
(byte offset + stored bounding box) is built in one pass and cached (LRU 6 files).
Each request then parses geometry ONLY for records whose bbox is in the viewport
AND is at least ~1 screen pixel across — so a city view of a 122 MB / 449k-record
road layer parses ~a thousand records, not all of them.

Two knobs, both LOSSLESS at high zoom (geometry is always re-read from the .shp):
  bbox = [w,s,e,n]  -> only features whose stored record bbox intersects the view
  zoom = px/degree  -> drop vertices AND whole features finer than ~1 pixel
                       (as you zoom in, the pixel gets smaller -> full detail returns;
                        with no zoom given, every vertex of every feature is emitted)

Coordinates are raw WGS84 lon/lat degrees (verified: no .prj, values in [-184,180]x[-90,90]);
they feed the renderer's equirectangular proj(lon,lat) directly with no transform.
"""
import os, struct, mmap, threading, math

HERE = os.path.dirname(os.path.abspath(__file__))
# analysis/ is a sibling of Modern-Rebuild/ in both the main project and the backup
ML_ROOT = os.path.normpath(os.path.join(HERE, "..", "Modern-Rebuild", "original-files", "map-libraries"))

POLY_TYPES  = (3, 5, 13, 15, 23, 25)   # PolyLine / Polygon (+Z/+M share the 2D layout)
POINT_TYPES = (1, 11, 21)              # Point (+Z/+M)
MPT_TYPES   = (8, 18, 28)              # MultiPoint (+Z/+M)


# ---------------------------------------------------------------- lib+id -> .shp path
_INDEX = None
def _build_index():
    """Map (LIB_UPPER, theme_id_lower) -> absolute .shp path.
       Flat region (Usa):       STEM          -> id 'dtl_st'
       Sub-foldered (Eurnasia): <cat>/<STEM>  -> id 'bnd_coastl'  """
    idx = {}
    if not os.path.isdir(ML_ROOT):
        return idx
    for region in os.listdir(ML_ROOT):
        rdir = os.path.join(ML_ROOT, region)
        if not os.path.isdir(rdir):
            continue
        lib = region.upper()
        for dirpath, _dirs, files in os.walk(rdir):
            for fn in files:
                if not fn.lower().endswith(".shp"):
                    continue
                stem = fn[:-4]
                rel = os.path.relpath(os.path.join(dirpath, fn), rdir)
                parts = rel.replace("\\", "/").split("/")
                tid = (parts[-2] + "_" + stem) if len(parts) >= 2 else stem
                idx[(lib, tid.lower())] = os.path.join(dirpath, fn)
    return idx

def _resolve(lib, tid):
    global _INDEX
    if _INDEX is None:
        _INDEX = _build_index()
    path = _INDEX.get((str(lib).upper(), str(tid).lower()))
    if not path:
        raise FileNotFoundError("no shapefile for lib=%s id=%s" % (lib, tid))
    if not os.path.abspath(path).startswith(ML_ROOT):
        raise PermissionError("path outside map-libraries")
    return path

# ---------------------------------------------------------------- mmap + record-bbox index cache
_CACHE = {}   # path -> {mt, mm, file, shapetype, recs:[(off,clen,xmin,ymin,xmax,ymax)], names, refs, evicted}
_ORDER = []   # LRU order of paths
_LRU_MAX = 16  # the map asks for up to 8 base-map files + every theme at once
_LOCK = threading.Lock()   # the engine is a ThreadingHTTPServer: requests run concurrently

def _close(c):
    try: c["mm"].close(); c["file"].close()
    except Exception: pass

def _acquire(path):
    """Cached entry for `path`, pinned against eviction until _release(). An entry evicted
       while another request is still reading it is closed by the last reader, never under it."""
    with _LOCK:
        c = _load(path)
        c["refs"] += 1
        return c

def _release(c):
    with _LOCK:
        c["refs"] -= 1
        if c["evicted"] and c["refs"] == 0:
            _close(c)

def _load(path):
    mt = os.path.getmtime(path)
    c = _CACHE.get(path)
    if c and c["mt"] == mt:
        _ORDER.remove(path); _ORDER.append(path)
        return c
    if c:                                        # file changed on disk: retire the stale entry
        _CACHE.pop(path, None); _ORDER.remove(path); c["evicted"] = True
        if c["refs"] == 0: _close(c)
    f = open(path, "rb")
    mm = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
    n = len(mm)
    shapetype = struct.unpack("<i", mm[32:36])[0]
    recs = []; off = 100
    while off + 8 <= n:
        clen = struct.unpack(">i", mm[off+4:off+8])[0] * 2
        c0 = off + 8
        if c0 + 4 > n:
            break
        st = struct.unpack("<i", mm[c0:c0+4])[0]
        if (st in POLY_TYPES or st in MPT_TYPES) and c0 + 36 <= n:
            xmin, ymin, xmax, ymax = struct.unpack("<4d", mm[c0+4:c0+36])
        elif st in POINT_TYPES and c0 + 20 <= n:
            x, y = struct.unpack("<2d", mm[c0+4:c0+20]); xmin = xmax = x; ymin = ymax = y
        else:
            xmin = ymin = xmax = ymax = 0.0
        recs.append((c0, clen, xmin, ymin, xmax, ymax))
        off = c0 + clen
    c = {"mt": mt, "mm": mm, "file": f, "shapetype": shapetype, "recs": recs, "names": None, "refs": 0, "evicted": False}
    _CACHE[path] = c; _ORDER.append(path)
    while len(_ORDER) > _LRU_MAX:                # LRU evict to bound memory
        old = _ORDER.pop(0)
        oc = _CACHE.pop(old, None)
        if oc:
            oc["evicted"] = True
            if oc["refs"] == 0: _close(oc)       # still being read -> the reader closes it in _release
    return c

# ---------------------------------------------------------------- geometry (one record)
def _parts_at(mm, c0):
    """Parse ONE record at content offset c0 -> list of [(x,y),...] rings (single point -> [[(x,y)]])."""
    st = struct.unpack("<i", mm[c0:c0+4])[0]
    if st in POINT_TYPES:
        x, y = struct.unpack("<2d", mm[c0+4:c0+20])
        return [[(x, y)]]
    if st in MPT_TYPES:
        npts = struct.unpack("<i", mm[c0+36:c0+40])[0]
        po = c0 + 40
        flat = struct.unpack("<%dd" % (2*npts), mm[po:po+16*npts])
        return [list(zip(flat[0::2], flat[1::2]))]
    nparts, npts = struct.unpack("<2i", mm[c0+36:c0+44])
    ps = c0 + 44
    parts = struct.unpack("<%di" % nparts, mm[ps:ps+4*nparts])
    po = ps + 4*nparts
    rings = []
    for k in range(nparts):
        a = parts[k]; b = parts[k+1] if k+1 < nparts else npts
        flat = struct.unpack("<%dd" % (2*(b-a)), mm[po+a*16 : po+b*16])
        rings.append(list(zip(flat[0::2], flat[1::2])))
    return rings

def _thin(pts, tol):
    """Drop vertices within `tol` degrees of the last kept one. Endpoints always kept.
       tol<=0 returns the input unchanged (bit-for-bit full resolution)."""
    if tol <= 0 or len(pts) < 3:
        return pts
    t2 = tol * tol
    out = [pts[0]]; lx, ly = pts[0]
    for x, y in pts[1:-1]:
        dx = x - lx; dy = y - ly
        if dx*dx + dy*dy >= t2:
            out.append((x, y)); lx, ly = x, y
    out.append(pts[-1])
    return out

def _dev(x, y, px):
    """MapObjects' map-to-pixel step (AFLT20 EDisplay::ToDevice 0x28333220): (int)(x * s + tx), (int)(y * -s + ty)."""
    s, tx, ty = px
    return (int(x * s + tx), int(y * -s + ty))

def _pix_thin(pts, px):
    """Exact, lossless thinning for MapObjects' drawing: it truncates every vertex to a whole screen pixel (_dev),
       so a vertex on the same pixel as the last kept one adds no pixel."""
    out = []; lp = None
    for x, y in pts:
        q = _dev(x, y, px)                                      # MapObjects' (int) cast, toward zero
        if q != lp:
            out.append((x, y)); lp = q
    if pts and out[-1] != pts[-1]:
        out[-1] = pts[-1]                                       # keep the true last vertex (same pixel as the one it replaces)
    return out

# ---------------------------------------------------------------- .dbf names (points)
NAME_CANDIDATES = ["NAME", "AREANAME", "txt", "NAM", "FEATURE", "FULLNAME", "FEATURE_NA", "NAMELSAD"]
BAD = {"", "UNK", "UNKNOWN", "N/A", "NA", "UNNAMED", "0"}

def _read_names(dbf_path):
    if not os.path.isfile(dbf_path):
        return []
    with open(dbf_path, "rb") as f:
        head0 = f.read(32)
        numrec = struct.unpack("<I", head0[4:8])[0]
        hlen   = struct.unpack("<H", head0[8:10])[0]
        rlen   = struct.unpack("<H", head0[10:12])[0]
        f.seek(0); head = f.read(hlen)
        fields = {}; pos = 1; o = 32
        while o + 32 <= hlen and head[o] != 0x0d:
            nm = head[o:o+11].split(b"\x00")[0].decode("latin1").upper()
            flen = head[o+16]
            fields[nm] = (pos, flen); pos += flen; o += 32
        key = next((cd.upper() for cd in NAME_CANDIDATES if cd.upper() in fields), None)
        if key is None:
            return [""] * numrec
        fpos, flen = fields[key]
        f.seek(hlen); out = []
        for _ in range(numrec):
            rec = f.read(rlen)
            if len(rec) < rlen:
                break
            out.append(rec[fpos:fpos+flen].decode("latin1", "replace").strip())
        return out

# ---------------------------------------------------------------- the engine handler
def features(inp):
    """POST /features  {lib,id,bbox:[w,s,e,n]|null, zoom:px_per_degree|null}
       -> {id, kind, feats, count}   (kind = structural: 'point' | 'line' | 'poly')"""
    lib = inp["lib"]; tid = inp["id"]
    bbox = inp.get("bbox"); zoom = inp.get("zoom")
    tol = (0.5 / zoom) if (zoom and zoom > 0) else 0.0          # vertex thinning; 0 => full res
    minspan = (0.8 / zoom) if (zoom and zoom > 0) else 0.0      # drop whole features finer than ~1px
    px = inp.get("px")                                          # {s, tx, ty}: the screen's pixel grid -> exact per-pixel thinning
    if px:
        px = (float(px["s"]), float(px["tx"]), float(px["ty"])); minspan = 0.0
    if bbox:
        w, s, e, n = float(bbox[0]), float(bbox[1]), float(bbox[2]), float(bbox[3])
    else:
        w = s = e = n = None
    path = _resolve(lib, tid)
    c = _acquire(path)
    try:
        return _features(c, path, tid, bbox, w, s, e, n, tol, minspan, inp.get("label"), px)
    finally:
        _release(c)


def _features(c, path, tid, bbox, w, s, e, n, tol, minspan, inp_label=None, px=None):
    mm = c["mm"]; recs = c["recs"]
    is_point = c["shapetype"] in (POINT_TYPES + MPT_TYPES)

    if is_point:
        if inp_label:                                           # Annotate: names from the layer's LabelPlacer field
            hlen, rlen, fields, order = _dbf_fields(c, path[:-4] + ".dbf")
            fp = fields.get(inp_label.upper())
            names = []
            if fp:
                with open(path[:-4] + ".dbf", "rb") as f:
                    f.seek(hlen); data = f.read(rlen * len(recs))
                names = [data[k * rlen + fp[0]:k * rlen + fp[0] + fp[1]].decode("latin1", "replace").strip() for k in range(len(recs))]
        else:
            if c["names"] is None:
                nm = _read_names(path[:-4] + ".dbf")
                with _LOCK:
                    if c["names"] is None: c["names"] = nm
            names = c["names"]
        feats = []
        # MapObjects draws EVERY point. Identical markers on the same screen spot draw the same pixels, so a point is
        # only dropped when one is already sent for its half-pixel cell at this zoom (lossless for the picture).
        cell = tol                                              # tol = 0.5 / zoom = half a screen pixel in degrees
        last = {}                                               # cell -> index in feats of the LAST point there (it is the one on top)
        for i, (c0, clen, xmin, ymin, xmax, ymax) in enumerate(recs):
            if bbox is not None and (xmax < w or xmin > e or ymax < s or ymin > n):
                continue
            for (x, y) in _parts_at(mm, c0)[0]:
                nm = names[i] if i < len(names) else ""
                keep = bool(nm) if inp_label else (nm and nm not in BAD)   # Annotate labels every value, as the LabelPlacer does
                if px:                                          # markers on the same truncated pixel draw identically
                    key = _dev(x, y, px)
                elif cell:
                    key = (int(x // cell), int(y // cell))
                else:
                    key = None
                if key is not None:
                    if key in last:
                        feats[last[key]] = None                 # an earlier point in this cell is covered by this one
                    last[key] = len(feats)
                feats.append([x, y, nm] if keep else [x, y])
        feats = [f for f in feats if f is not None]
        return {"id": tid, "kind": "point", "feats": feats, "count": len(feats)}

    feats = []; labels = []
    is_poly = c["shapetype"] in (5, 15, 25)
    lab = (inp_label or "").upper()                             # Annotate: the layer's LabelPlacer field
    if lab:
        hlen, rlen, fields, order = _dbf_fields(c, path[:-4] + ".dbf")
        fpos = fields.get(lab); dbf = open(path[:-4] + ".dbf", "rb") if fpos else None
    for i, (c0, clen, xmin, ymin, xmax, ymax) in enumerate(recs):
        if bbox is not None and (xmax < w or xmin > e or ymax < s or ymin > n):
            continue
        if minspan and (xmax - xmin) < minspan and (ymax - ymin) < minspan:
            continue                                            # sub-pixel feature: skip when zoomed out
        parts = _parts_at(mm, c0)
        for part in parts:
            if px:
                p = _pix_thin(part, px)
                if len(p) < 2:
                    continue                                    # every point on one pixel: GDI draws nothing
            else:
                p = _thin(part, tol)
            if len(p) >= 2:
                feats.append([[x, y] for (x, y) in p])
        if lab and fpos:
            dbf.seek(hlen + i * rlen + fpos[0]); txt = dbf.read(fpos[1]).decode("latin1", "replace").strip()
            if not txt:
                continue
            if is_poly:                                         # EPolygon::GetMainPartCentroid (AFLT20 0x283617a0)
                best = None
                for part in parts:
                    a = sx = sy = 0.0
                    for (x1, y1), (x2, y2) in zip(part, part[1:]):
                        cr = x2 * y1 - x1 * y2; a += cr; sx += (x1 + x2) * cr; sy += (y1 + y2) * cr
                    if a != 0 and (best is None or a / 2 > best[0]):
                        best = (a / 2, sx / (3 * a), sy / (3 * a))
                if best:
                    labels.append([txt, best[1], best[2]])
            else:                                               # text bent along the line (DrawSplinedText): longest part
                lp = max(parts, key=len)
                lp = _thin(lp, tol)
                labels.append([txt, [[x, y] for (x, y) in lp]])
    if lab and fpos:
        dbf.close()
    kind = "poly" if is_poly else "line"
    out = {"id": tid, "kind": kind, "feats": feats, "count": len(feats)}
    if lab:
        out["labels"] = labels
    return out



# ---------------------------------------------------------------- Identify a Feature (GPA4 map mode 6, 0x45f5a0)
def _dbf_fields(c, dbf_path):
    """Header of the layer's .dbf, cached on the entry: (hlen, rlen, {FIELD_UPPER: (pos, len)}, [field order])."""
    if c.get("dbf") is None:
        with open(dbf_path, "rb") as f:
            head0 = f.read(32)
            hlen = struct.unpack("<H", head0[8:10])[0]; rlen = struct.unpack("<H", head0[10:12])[0]
            f.seek(0); head = f.read(hlen)
        fields, order, pos, o = {}, [], 1, 32
        while o + 32 <= hlen and head[o] != 0x0d:
            nm = head[o:o+11].split(b"\x00")[0].decode("latin1").upper()
            fl = head[o+16]; fields[nm] = (pos, fl); order.append(nm); pos += fl; o += 32
        c["dbf"] = (hlen, rlen, fields, order)
    return c["dbf"]


def _seg_dist2(px, py, ax, ay, bx, by):
    dx, dy = bx - ax, by - ay; l2 = dx * dx + dy * dy
    t = 0.0 if l2 == 0 else max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / l2))
    qx, qy = ax + t * dx - px, ay + t * dy - py
    return qx * qx + qy * qy


def _near(parts, shapetype, x, y, tol):
    """MapObjects SearchByDistance test: point within tol / line within tol / polygon containing the point or within tol of its edge."""
    t2 = tol * tol
    if shapetype in POINT_TYPES + MPT_TYPES:
        return any((px - x) ** 2 + (py - y) ** 2 <= t2 for part in parts for (px, py) in part)
    for part in parts:
        for k in range(len(part) - 1):
            if _seg_dist2(x, y, part[k][0], part[k][1], part[k+1][0], part[k+1][1]) <= t2:
                return True
    if shapetype in (5, 15, 25):                      # even-odd over every ring (holes are opposite rings)
        inside = False
        for part in parts:
            n = len(part)
            for k in range(n - 1):
                (x1, y1), (x2, y2) = part[k], part[k+1]
                if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
                    inside = not inside
        return inside
    return False


def identify(inp):
    """POST {dialog:'identify', inputs:{lib, layers:[{id, fields:[...]}] (top layer first), x, y, tol}}
       -> {rows:[...]}: for each layer, the FIRST record within tol of (x,y); its non-empty values of the
       theme's Identify fields, in .dbf field order (what GPA4 adds to the Identify Feature list)."""
    lib = inp["lib"]; x = float(inp["x"]); y = float(inp["y"]); tol = float(inp.get("tol") or 0)
    rows = []
    for L in inp.get("layers", []):
        want = [f.upper() for f in (L.get("fields") or [])]
        if not want:
            continue
        path = _resolve(lib, L["id"])
        c = _acquire(path)
        try:
            mm = c["mm"]; st = c["shapetype"]
            for i, (c0, clen, xmin, ymin, xmax, ymax) in enumerate(c["recs"]):
                if xmax < x - tol or xmin > x + tol or ymax < y - tol or ymin > y + tol:
                    continue
                if not _near(_parts_at(mm, c0), st, x, y, tol):
                    continue
                hlen, rlen, fields, order = _dbf_fields(c, path[:-4] + ".dbf")
                with open(path[:-4] + ".dbf", "rb") as f:
                    f.seek(hlen + i * rlen); rec = f.read(rlen)
                for nm in order:
                    if nm in want:
                        pos, fl = fields[nm]
                        v = rec[pos:pos+fl].decode("latin1", "replace").strip()
                        if v:
                            rows.append(v)
                break
        finally:
            _release(c)
    return {"rows": rows}


# ---------------------------------------------------------------- Find a Feature (dialog 142, 0x41c8e0 / 0x41d340)
def find(inp):
    """POST {dialog:'find', inputs:{lib, id, fields:[name_field, second_field?], text}}
       GPA4 runs SearchExpression "(<name_field> Like '%<text>%')" over the WHOLE layer (case-sensitive) and lists
       "<name>, <second>" (or "<name>") per match in record order. -> {rows:[{txt, rec, t, bbox}]}"""
    lib = inp["lib"]; tid = inp["id"]; text = inp.get("text") or ""
    flds = [f.upper() for f in (inp.get("fields") or [])]
    if not flds or not text:
        return {"rows": []}
    path = _resolve(lib, tid); dbf = path[:-4] + ".dbf"
    c = _acquire(path)
    try:
        hlen, rlen, fields, order = _dbf_fields(c, dbf)
        if flds[0] not in fields:
            return {"rows": []}
        p0, l0 = fields[flds[0]]
        p1, l1 = fields[flds[1]] if len(flds) > 1 and flds[1] in fields else (None, 0)
        st = c["shapetype"]
        t = "point" if st in POINT_TYPES + MPT_TYPES else ("poly" if st in (5, 15, 25) else "line")
        rows = []; recs = c["recs"]; needle = text.encode("latin1", "replace")
        with open(dbf, "rb") as f:
            f.seek(hlen); data = f.read(rlen * len(recs))
        for i in range(len(recs)):
            r = data[i * rlen:(i + 1) * rlen]
            if len(r) < rlen:
                break
            v = r[p0:p0 + l0].rstrip(b" ")
            if needle not in v:
                continue
            txt = v.decode("latin1", "replace").strip()
            if len(flds) > 1:                         # "%s, %s" whenever the theme names a second field (Bruce's "Mount Rainier," = empty/absent ST)
                txt += ", " + (r[p1:p1 + l1].decode("latin1", "replace").strip() if p1 is not None else "")
            c0, clen, xmin, ymin, xmax, ymax = recs[i]
            rows.append({"txt": txt, "rec": i, "t": t, "bbox": [xmin, ymin, xmax, ymax]})
        return {"rows": rows}
    finally:
        _release(c)


def shape(inp):
    """POST {dialog:'shape', inputs:{lib, id, rec}} -> {parts:[[[x,y],...],...]} - one record's geometry (for FlashShape)."""
    path = _resolve(inp["lib"], inp["id"])
    c = _acquire(path)
    try:
        c0 = c["recs"][int(inp["rec"])][0]
        return {"parts": [[[x, y] for (x, y) in part] for part in _parts_at(c["mm"], c0)]}
    finally:
        _release(c)

if __name__ == "__main__":
    import json, sys, time
    lib = sys.argv[1] if len(sys.argv) > 1 else "USA"
    tid = sys.argv[2] if len(sys.argv) > 2 else "dtl_st"
    t = time.time(); out = features({"lib": lib, "id": tid, "bbox": None, "zoom": None})
    vtot = sum(len(p) for p in out["feats"]) if out["kind"] != "point" else len(out["feats"])
    print("lib=%s id=%s kind=%s features=%d vertices=%d in %.0f ms"
          % (lib, tid, out["kind"], out["count"], vtot, (time.time()-t)*1000))
