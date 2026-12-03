"""
MapObjects LT 2 drawing that rests on Windows GDI itself, produced here with the same GDI calls:

1. Text glyphs (AFLT20.dll ETextSymbol::Draw / Glyph::Draw). ETextSymbol::SetupDC builds the reference font: the
   TextSymbol's LOGFONT with lfHeight = 40 (cell height) at the default font size, OUT_TT_ONLY_PRECIS.
   ETextSymbol::Draw selects it, reads TEXTMETRIC and sets scale = Height(px) / (tmAscent - tmInternalLeading). Each
   character is drawn by Glyph::Draw: GetGlyphOutline GGO_BITMAP with MAT2 = [c*s, -n*s, n*s, c*s] (FIXED, truncated),
   where c, n = cos, sin of -rotation as floats. The advance is GetTextExtentPoint32(char).cx * scale. Underline and
   strikeout: a pen of OUTLINETEXTMETRICA size * scale, offset by its position * scale.
   From tmHeight x scale 400 up the glyphs are GGO_NATIVE outlines (Glyph::GlyphToPolygons, ported below). 388 MapObjects
   renders (3 fonts, heights 0.3-30 map units, 4 alignments, bold / italic / underline, 6 rotations, fractional anchors,
   400+ px) match pixel for pixel.

2. Pens wider than 1 px (AFLT20 ELineSymbol::CreatePen 0x28356c60): solid = CreatePen(PS_SOLID, w); dashed styles =
   ExtCreatePen(PS_GEOMETRIC | style, w) with round ends and joins; each part one Polyline of its truncated vertices, repeated
   points kept. Real MapObjects renders of 16 polylines (solid at Size 1-10, the four dash styles at Size 2, 3, 5, 8) match
   pixel for pixel.

3. Map.FlashShape (AFLT20 EDevice::FlashPoly / FlashLines / FlashPoint): R2_NOT polygon with black pen and brush, 5 px
   PolyPolyline, Ellipse(x-5, y-5, x+5, y+5).

4. The TrackCircle rubber band: R2_NOTXORPEN Ellipse outline with the black pen (MOLT20 tracker 0x2800d190).

Windows only (gdi32); on other systems these report unavailable and the page keeps its own drawing.
"""
import ctypes, math, struct, sys

LFHEIGHT = 40
_ok = sys.platform == "win32"
if _ok:
    import ctypes.wintypes as wt
    gdi = ctypes.windll.gdi32
    gdi.GetGlyphOutlineW.restype = wt.DWORD
    gdi.CreateFontW.restype = ctypes.c_void_p
    gdi.CreateCompatibleDC.restype = ctypes.c_void_p
    gdi.SelectObject.restype = ctypes.c_void_p
    gdi.SelectObject.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    gdi.DeleteObject.argtypes = [ctypes.c_void_p]
    gdi.DeleteDC.argtypes = [ctypes.c_void_p]
    gdi.GetTextMetricsW.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    gdi.GetGlyphOutlineW.argtypes = [ctypes.c_void_p, ctypes.c_uint, ctypes.c_uint, ctypes.c_void_p, ctypes.c_uint, ctypes.c_void_p, ctypes.c_void_p]
    gdi.GetTextExtentPoint32W.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p, ctypes.c_int, ctypes.c_void_p]
    gdi.GetOutlineTextMetricsA.argtypes = [ctypes.c_void_p, ctypes.c_uint, ctypes.c_void_p]
    gdi.CreateBitmap.restype = ctypes.c_void_p
    gdi.CreatePen.restype = ctypes.c_void_p
    gdi.ExtCreatePen.restype = ctypes.c_void_p
    gdi.PatBlt.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint]
    gdi.Polyline.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int]
    gdi.GetBitmapBits.argtypes = [ctypes.c_void_p, ctypes.c_long, ctypes.c_void_p]

class _TM(ctypes.Structure):
    _fields_ = [(n, ctypes.c_long) for n in ("h", "asc", "desc", "il", "el", "ave", "max", "wt", "ovh", "dax", "day")] + \
               [(n, ctypes.c_wchar) for n in "abcd"] + [(n, ctypes.c_ubyte) for n in ("it", "ul", "so", "pf", "cs")]
class _MAT2(ctypes.Structure): _fields_ = [("m11", ctypes.c_int), ("m12", ctypes.c_int), ("m21", ctypes.c_int), ("m22", ctypes.c_int)]
class _GM(ctypes.Structure): _fields_ = [("bbx", ctypes.c_uint), ("bby", ctypes.c_uint), ("ox", ctypes.c_long), ("oy", ctypes.c_long), ("cix", ctypes.c_short), ("ciy", ctypes.c_short)]
class _SZ(ctypes.Structure): _fields_ = [("cx", ctypes.c_long), ("cy", ctypes.c_long)]

def _f32(v): return struct.unpack("<f", struct.pack("<f", v))[0]
def _ftol(v): return int(v)          # MSVC _ftol truncates toward zero

# ---- Glyph::GlyphToPolygons / Glyph::CrackQSpline (AFLT20 0x28351b80 / 0x28351710), ported; checked against the DLL's own
# routine on 756 glyphs (3 fonts, 6 sizes and styles): identical point lists.
def _trunc16(v): return int(v / 65536) if v >= 0 else -int(-v / 65536)
def _rnd16(v): return (v >> 16) + (1 if (v & 0xffff) > 0x7fff else 0)
def _cdiv2(a): return int(a / 2) if a >= 0 else -int(-a / 2)
def _crack(qs, out, at):
    # the spline's three FIXED points are shifted in place (x - 1/2, y + 1/2) and cut toward zero
    A, B, C, D, E, F = [_trunc16(v) for v in (qs[0] - 0x8000, qs[1] + 0x8000, qs[2] - 0x8000, qs[3] + 0x8000, qs[4] - 0x8000, qs[5] + 0x8000)]
    ax2 = A - 2 * C + E; ax1 = 2 * C - 2 * A; ay2 = B - 2 * D + F; ay1 = 2 * D - 2 * B
    rx = abs((A - C) - (E + C)); ry = abs((B - D) - (F + D))
    n = int((2 * rx + ry) if rx > ry else (2 * ry + rx)); k = 1
    if n > 32:
        while n > 32: n >>= 2; k += 1
        if k > 8: k = 8
    dt = 1.0 / k; t = 0.0; i = at
    while True:
        while len(out) <= i: out.append(None)
        out[i] = (int(A + (t * ax1 + t * t * ax2)), int(B + (t * ay1 + t * t * ay2))); i += 1
        t += dt
        if not (t < 1.0): break
    while len(out) <= i: out.append(None)
    out[i] = (E, F)
    return k + 1
def _to_polys(raw):
    """TTPOLYGONHEADER records -> [[x0, y0, x1, y1, ...], ...] in pixels, y down, relative to the glyph origin."""
    pts = []; counts = []; pos = 0; n = len(raw); idx = 0
    while pos < n:
        cb, typ = struct.unpack_from("<II", raw, pos)
        if typ != 24 or cb <= 0: return None
        sx, sy = struct.unpack_from("<ii", raw, pos + 8)
        start = idx; cnt = 0; c = pos + 16; end = pos + cb
        while c < end:
            kind, npt = struct.unpack_from("<HH", raw, c)
            P = [struct.unpack_from("<ii", raw, c + 4 + 8 * j) for j in range(npt)]
            prev = struct.unpack_from("<ii", raw, c - 8)
            if kind == 1:
                for (x, y) in P:
                    while len(pts) <= idx: pts.append(None)
                    pts[idx] = (_rnd16(x), _rnd16(y)); idx += 1; cnt += 1
                used = npt
            elif kind == 2:
                j = 0; q0 = prev
                while True:
                    ctrl = P[j]
                    if j + 1 == npt - 1: endp = P[j + 1]; j += 2
                    else: endp = (_cdiv2(P[j][0] + P[j + 1][0]), _cdiv2(P[j][1] + P[j + 1][1])); j += 1
                    r = _crack((q0[0], q0[1], ctrl[0], ctrl[1], endp[0], endp[1]), pts, idx)
                    idx += r; cnt += r
                    q0 = (endp[0] - 0x8000, endp[1] + 0x8000)   # the next spline starts at the shifted end point
                    if j >= npt: break
                used = j
            else: return None
            c += 4 + 8 * used
        while len(pts) <= idx + 1: pts.append(None)
        pts[idx] = (_rnd16(sx), _rnd16(sy)); pts[idx + 1] = pts[start]; idx += 2
        counts.append(cnt + 2); pos += cb
    flat = [(x, -y) for (x, y) in pts[:idx]]; res = []; k = 0
    for cn in counts:
        res.append([v for p in flat[k:k + cn] for v in p]); k += cn
    return res

def glyphs(inp):
    """inp: face, bold, italic, hpx (int pixel Height), rot (degrees), chars.
    Returns tm, scale, mode, the OUTLINETEXTMETRIC underscore / strikeout values and per character the
    GetTextExtentPoint32 cx with either the GGO_BITMAP bytes (rows padded to DWORDs) and glyph origin, or the outline
    polygons."""
    if not _ok: return {"error": "glyphs need Windows GDI"}
    face = str(inp.get("face") or "Times New Roman")[:31]
    bold = 700 if inp.get("bold") else 400
    italic = 1 if inp.get("italic") else 0
    hpx = int(inp.get("hpx") or 0)
    rot = float(inp.get("rot") or 0)
    chars = str(inp.get("chars") or "")
    hdc = gdi.CreateCompatibleDC(None)
    font = gdi.CreateFontW(LFHEIGHT, 0, 0, 0, bold, italic, 0, 0, 1, 7, 0, 0, 0, face)
    old = gdi.SelectObject(hdc, font)
    try:
        tm = _TM(); gdi.GetTextMetricsW(hdc, ctypes.byref(tm))
        out = {"tm": {"asc": tm.asc, "desc": tm.desc, "il": tm.il, "h": tm.h}}
        if tm.asc - tm.il <= 0 or hpx <= 0: out["glyphs"] = {}; return out
        sc = hpx / (tm.asc - tm.il); out["scale"] = sc
        otm = (ctypes.c_ubyte * 1024)()
        if gdi.GetOutlineTextMetricsA(hdc, 0xd4, otm):          # as ETextSymbol::Draw: the ANSI structure, 212 bytes
            b = bytes(otm)
            # OUTLINETEXTMETRICA: otmsStrikeoutSize @0xb4, otmsStrikeoutPosition @0xb8, otmsUnderscoreSize @0xbc, otmsUnderscorePosition @0xc0
            ss, sp, us, up = struct.unpack_from("<Iiii", b, 0xb4)
            out["otm"] = {"ss": ss, "sp": sp, "us": us, "up": up}
        if rot != 0:
            a = -rot * 0.017453293; c = _f32(math.cos(a)); n = _f32(math.sin(a))
        else:
            c, n = 1.0, 0.0
        mat = _MAT2(_ftol(c * sc * 65536.0), _ftol(n * sc * -65536.0), _ftol(n * sc * 65536.0), _ftol(c * sc * 65536.0))
        # ETextSymbol::Draw: nothing is drawn unless 2 <= tmHeight * scale <= 32767; below 400 the glyphs are
        # GGO_BITMAP bitmaps, from 400 up GGO_NATIVE outlines filled by PolyPolygon (Glyph::GlyphToPolygons)
        hs = tm.h * sc
        mode = "none" if not (2.0 <= hs <= 32767.0) else ("bitmap" if hs < 400.0 else "outline")
        out["mode"] = mode
        g = {}
        for ch in dict.fromkeys(chars):
            if mode == "outline":
                gm = _GM(); nb = gdi.GetGlyphOutlineW(hdc, ord(ch), 2, ctypes.byref(gm), 0, None, ctypes.byref(mat))
                polys = []
                if nb and nb != 0xFFFFFFFF:
                    buf = ctypes.create_string_buffer(nb)
                    gdi.GetGlyphOutlineW(hdc, ord(ch), 2, ctypes.byref(gm), nb, buf, ctypes.byref(mat))
                    polys = _to_polys(buf.raw[:nb]) or []
                sz = _SZ(); gdi.GetTextExtentPoint32W(hdc, ch, 1, ctypes.byref(sz))
                g[ch] = {"cx": sz.cx, "polys": polys}
                continue
            gm = _GM(); nb = gdi.GetGlyphOutlineW(hdc, ord(ch), 1, ctypes.byref(gm), 0, None, ctypes.byref(mat))
            raw = None                    # None: GDI returned no bitmap (a space); Glyph::Draw then blits w x h from its
            if nb and nb != 0xFFFFFFFF:   # reused buffer, i.e. from the previous character's bitmap
                buf = ctypes.create_string_buffer(nb)
                gdi.GetGlyphOutlineW(hdc, ord(ch), 1, ctypes.byref(gm), nb, buf, ctypes.byref(mat))
                raw = buf.raw[:nb].hex()  # rows padded to DWORDs, as GetGlyphOutline lays them out
            sz = _SZ(); gdi.GetTextExtentPoint32W(hdc, ch, 1, ctypes.byref(sz))
            g[ch] = {"w": gm.bbx, "h": gm.bby, "ox": gm.ox, "oy": gm.oy, "cx": sz.cx, "raw": raw}
        out["glyphs"] = g
        return out
    finally:
        gdi.SelectObject(hdc, old); gdi.DeleteObject(font); gdi.DeleteDC(hdc)

def widelines(inp):
    """Pens wider than 1 px: inp W, H (canvas), pen (width), style (0 solid, 1 dash, 2 dot, 3 dash-dot, 4 dash-dot-dot),
    lines = [[x0, y0, x1, y1, ...], ...] in whole pixels. Draws each line with Polyline on a W x H monochrome bitmap and
    returns the covered pixels as base64 rows (bit 7 = left, rows padded to 16 bits, 1 = drawn)."""
    if not _ok: return {"error": "pens need Windows GDI"}
    import base64
    W = max(1, min(8192, int(inp.get("W") or 1))); H = max(1, min(8192, int(inp.get("H") or 1)))
    pen_w = max(1, int(inp.get("pen") or 1)); style = int(inp.get("style") or 0)
    hdc = gdi.CreateCompatibleDC(None)
    bmp = gdi.CreateBitmap(W, H, 1, 1, None); ob = gdi.SelectObject(hdc, bmp)
    gdi.PatBlt(hdc, 0, 0, W, H, 0x00FF0062)                                   # WHITENESS
    if 1 <= style <= 4:
        class _LB(ctypes.Structure): _fields_ = [("s", ctypes.c_uint), ("c", ctypes.c_uint), ("h", ctypes.c_size_t)]
        lb = _LB(0, 0, 0)                                                         # BS_SOLID, black
        pen = gdi.ExtCreatePen(0x10000 | style, pen_w, ctypes.byref(lb), 0, None)  # PS_GEOMETRIC, round ends and joins
    else:
        pen = gdi.CreatePen(0, pen_w, 0)
    op = gdi.SelectObject(hdc, pen)
    try:
        for ln in inp.get("lines") or []:
            n = len(ln) // 2
            if n < 2: continue
            arr = (ctypes.c_long * (2 * n))(*[int(v) for v in ln[:2 * n]])
            gdi.Polyline(hdc, arr, n)
        st = ((W + 15) // 16) * 2
        buf = ctypes.create_string_buffer(st * H)
        gdi.GetBitmapBits(bmp, st * H, buf)
        inv = bytes(255 - b for b in buf.raw)                                    # monochrome: 0 = black = drawn
        return {"W": W, "H": H, "stride": st, "bits": base64.b64encode(inv).decode()}
    finally:
        gdi.SelectObject(hdc, op); gdi.DeleteObject(pen); gdi.SelectObject(hdc, ob); gdi.DeleteObject(bmp); gdi.DeleteDC(hdc)

def flash(inp):
    """Map.FlashShape's drawing (AFLT20 EDevice::FlashPoly 0x2832e560 / FlashLines 0x2832e670 / FlashPoint 0x2832e7c0): ROP2
    R2_NOT; polygon = PolyPolygon with the stock black pen and black brush (fill and outline each invert, so outline pixels
    inside the fill come back); line = PolyPolyline with CreatePen(PS_SOLID, 5); point = Ellipse(x-5, y-5, x+5, y+5) with the
    black pen and brush. inp: W, H, kind ('poly' | 'line' | 'point'), parts = [[x0, y0, x1, y1, ...], ...] in whole pixels.
    Returns the inverted pixels as base64 rows (bit 7 = left, rows padded to 16 bits, 1 = inverted)."""
    if not _ok: return {"error": "flash needs Windows GDI"}
    import base64
    W = max(1, min(8192, int(inp.get("W") or 1))); H = max(1, min(8192, int(inp.get("H") or 1)))
    kind = str(inp.get("kind") or "poly")
    parts = [[int(v) for v in pt] for pt in (inp.get("parts") or []) if len(pt) >= 2]
    hdc = gdi.CreateCompatibleDC(None)
    bmp = gdi.CreateBitmap(W, H, 1, 1, None); ob = gdi.SelectObject(hdc, bmp)
    gdi.PatBlt(hdc, 0, 0, W, H, 0x00FF0062)                                   # WHITENESS: inverted pixels turn black
    gdi.SetROP2.argtypes = [ctypes.c_void_p, ctypes.c_int]; gdi.SetROP2(hdc, 6)  # R2_NOT
    pen = None; oldp = oldb = None
    try:
        if kind == "line":
            pen = gdi.CreatePen(0, 5, 0); oldp = gdi.SelectObject(hdc, pen)
            pts = [v for pt in parts for v in pt]; cnt = [len(pt) // 2 for pt in parts]
            if cnt:
                gdi.PolyPolyline.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint]
                gdi.PolyPolyline(hdc, (ctypes.c_long * len(pts))(*pts), (ctypes.c_uint * len(cnt))(*cnt), len(cnt))
        else:
            gdi.GetStockObject.restype = ctypes.c_void_p
            oldp = gdi.SelectObject(hdc, gdi.GetStockObject(7)); oldb = gdi.SelectObject(hdc, gdi.GetStockObject(4))
            if kind == "point":
                gdi.Ellipse.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int]
                for pt in parts:
                    for k in range(0, len(pt) - 1, 2):
                        gdi.Ellipse(hdc, pt[k] - 5, pt[k + 1] - 5, pt[k] + 5, pt[k + 1] + 5)
            else:
                pts = [v for pt in parts for v in pt]; cnt = [len(pt) // 2 for pt in parts]
                if cnt:
                    gdi.PolyPolygon.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int]
                    gdi.PolyPolygon(hdc, (ctypes.c_long * len(pts))(*pts), (ctypes.c_int * len(cnt))(*cnt), len(cnt))
        st = ((W + 15) // 16) * 2
        buf = ctypes.create_string_buffer(st * H)
        gdi.GetBitmapBits(bmp, st * H, buf)
        return {"W": W, "H": H, "stride": st, "bits": base64.b64encode(bytes(255 - b for b in buf.raw)).decode()}
    finally:
        if oldb: gdi.SelectObject(hdc, oldb)
        if oldp: gdi.SelectObject(hdc, oldp)
        if pen: gdi.DeleteObject(pen)
        gdi.SelectObject(hdc, ob); gdi.DeleteObject(bmp); gdi.DeleteDC(hdc)

def rubber(inp):
    """MapObjects' TrackCircle rubber band (MOLT20 tracker 0x2800d190, circle rect 0x280048b0): on the control's DC with ROP2
    R2_NOTXORPEN, the stock black pen and the default white brush, Ellipse(cx - r, cy - r, cx + r, cy + r) - only the outline
    changes (inverted). inp: r. Returns the inverted pixels of Ellipse(0, 0, 2r, 2r) as base64 rows (bit 7 = left, rows
    padded to 16 bits), to be placed at (cx - r, cy - r)."""
    if not _ok: return {"error": "rubber needs Windows GDI"}
    import base64
    r = max(0, min(4096, int(inp.get("r") or 0))); W = H = 2 * r + 2
    hdc = gdi.CreateCompatibleDC(None)
    bmp = gdi.CreateBitmap(W, H, 1, 1, None); ob = gdi.SelectObject(hdc, bmp)
    gdi.PatBlt(hdc, 0, 0, W, H, 0x00FF0062)
    gdi.SetROP2.argtypes = [ctypes.c_void_p, ctypes.c_int]; gdi.SetROP2(hdc, 10)          # R2_NOTXORPEN
    gdi.GetStockObject.restype = ctypes.c_void_p
    oldp = gdi.SelectObject(hdc, gdi.GetStockObject(7)); oldb = gdi.SelectObject(hdc, gdi.GetStockObject(0))   # BLACK_PEN, WHITE_BRUSH
    try:
        gdi.Ellipse.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int]
        gdi.Ellipse(hdc, 0, 0, 2 * r, 2 * r)
        st = ((W + 15) // 16) * 2
        buf = ctypes.create_string_buffer(st * H)
        gdi.GetBitmapBits(bmp, st * H, buf)
        return {"W": W, "H": H, "stride": st, "bits": base64.b64encode(bytes(255 - b for b in buf.raw)).decode()}
    finally:
        gdi.SelectObject(hdc, oldb); gdi.SelectObject(hdc, oldp); gdi.SelectObject(hdc, ob); gdi.DeleteObject(bmp); gdi.DeleteDC(hdc)


# ---- x87 FSIN / FCOS on this PC's own FPU (GPA4's overlay generator 0x4301e0 uses the raw x87 register results;
#      CPU vendors differ in the last bit, so the exact values come from the hardware that would run GPA4).
#      A small loop in this process: fninit; fldcw [r9]; per value: fld qword [rcx]; fsin|fcos; fstp tbyte [rdx].
_X87 = {}
def _x87fn(opbyte):
    f = _X87.get(opbyte)
    if f is None:
        k = ctypes.windll.kernel32
        k.VirtualAlloc.restype = ctypes.c_void_p
        k.VirtualAlloc.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_uint32, ctypes.c_uint32]
        code = bytes([0xDB, 0xE3, 0x41, 0xD9, 0x29,             # fninit; fldcw [r9]
                      0x4D, 0x85, 0xC0, 0x74, 0x13,             # loop: test r8,r8; jz done
                      0xDD, 0x01, 0xD9, opbyte, 0xDB, 0x3A,     # fld qword [rcx]; fsin|fcos; fstp tbyte [rdx]
                      0x48, 0x83, 0xC1, 0x08, 0x48, 0x83, 0xC2, 0x10, 0x49, 0xFF, 0xC8,   # rcx+=8; rdx+=16; r8--
                      0xEB, 0xE8,                               # jmp loop
                      0xDB, 0xE3, 0xC3])                        # done: fninit; ret
        buf = k.VirtualAlloc(None, 64, 0x3000, 0x40)
        ctypes.memmove(buf, code, len(code))
        f = _X87[opbyte] = ctypes.CFUNCTYPE(None, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint64, ctypes.c_void_p)(buf)
    return f

def x87trig(inp):
    """inp: {"op": "sin"|"cos", "x": [16-hex-digit IEEE doubles]} -> {"r": [[mantissa hex, sign+exponent], ...]}."""
    xs = inp.get("x") or []
    n = len(xs)
    if not n: return {"r": []}
    src = (ctypes.c_double * n)(*[struct.unpack("<d", bytes.fromhex(h)[::-1])[0] for h in xs])
    dst = ctypes.create_string_buffer(16 * n)
    cw = ctypes.c_uint16(0x027F)                                # GPA4's FPU: PC=53, round to nearest, exceptions masked
    _x87fn(0xFE if inp.get("op") == "sin" else 0xFF)(ctypes.addressof(src), ctypes.addressof(dst), n, ctypes.addressof(cw))
    out = []
    for i in range(n):
        m, se = struct.unpack_from("<QH", dst, 16 * i)
        out.append(["%016x" % m, se])
    return {"r": out}


# ---- Legend tree labels drawn by Windows with the tree's own font (GPA4 0x4400b0: SysTreeView32 + WM_SETFONT
#      DEFAULT_GUI_FONT; the root item has TVIS_BOLD). One cell per label = the tree's text rectangle: the text width
#      plus 2 px each side, one item (16 px) high, background filled (ExtTextOut ETO_OPAQUE). sel = selected in a focused
#      tree: COLOR_HIGHLIGHT / COLOR_HIGHLIGHTTEXT plus the dotted focus rectangle.
def uitext(inp):
    """inp: {"items": [{"t": text, "b": bold, "sel": selected}], "h": item height, "y": text top} ->
    {"items": [{"w": width, "h": height, "bgra": base64 rows top-down}]}"""
    if not _ok: return {"error": "labels need Windows GDI"}
    import base64
    user = ctypes.windll.user32
    user.GetSysColor.restype = ctypes.c_uint32
    H = int(inp.get("h") or 16); Y = int(inp.get("y") if inp.get("y") is not None else 1)
    class LOGFONTW(ctypes.Structure):
        _fields_ = [("h", ctypes.c_long), ("w", ctypes.c_long), ("esc", ctypes.c_long), ("ori", ctypes.c_long), ("wt", ctypes.c_long),
                    ("it", ctypes.c_byte), ("un", ctypes.c_byte), ("so", ctypes.c_byte), ("cs", ctypes.c_byte), ("op", ctypes.c_byte),
                    ("cp", ctypes.c_byte), ("q", ctypes.c_byte), ("pf", ctypes.c_byte), ("face", ctypes.c_wchar * 32)]
    class BMIH(ctypes.Structure):
        _fields_ = [("size", ctypes.c_uint32), ("w", ctypes.c_long), ("h", ctypes.c_long), ("planes", ctypes.c_uint16), ("bpp", ctypes.c_uint16),
                    ("comp", ctypes.c_uint32), ("isz", ctypes.c_uint32), ("xp", ctypes.c_long), ("yp", ctypes.c_long), ("cu", ctypes.c_uint32), ("ci", ctypes.c_uint32)]
    class SIZE(ctypes.Structure): _fields_ = [("cx", ctypes.c_long), ("cy", ctypes.c_long)]
    class RECT(ctypes.Structure): _fields_ = [("l", ctypes.c_long), ("t", ctypes.c_long), ("r", ctypes.c_long), ("b", ctypes.c_long)]
    gdi.GetStockObject.restype = ctypes.c_void_p
    gdi.CreateFontIndirectW.restype = ctypes.c_void_p
    gdi.CreateDIBSection.restype = ctypes.c_void_p
    gdi.CreateDIBSection.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint, ctypes.POINTER(ctypes.c_void_p), ctypes.c_void_p, ctypes.c_uint32]
    gfont = gdi.GetStockObject(17)                                                     # DEFAULT_GUI_FONT
    lf = LOGFONTW(); gdi.GetObjectW(ctypes.c_void_p(gfont), ctypes.sizeof(lf), ctypes.byref(lf)); lf.wt = 700
    bfont = gdi.CreateFontIndirectW(ctypes.byref(lf))                                  # comctl32's bold item font
    hdc = gdi.CreateCompatibleDC(None)
    out = []
    try:
        for it in inp.get("items") or []:
            t = str(it.get("t") or ""); f = bfont if it.get("b") else gfont
            of = gdi.SelectObject(hdc, ctypes.c_void_p(f))
            sz = SIZE(); gdi.GetTextExtentPoint32W(ctypes.c_void_p(hdc), t, len(t), ctypes.byref(sz))
            W = sz.cx + 4
            bi = BMIH(ctypes.sizeof(BMIH), W, -H, 1, 32, 0, 0, 0, 0, 0, 0); bits = ctypes.c_void_p()
            bmp = gdi.CreateDIBSection(hdc, ctypes.byref(bi), 0, ctypes.byref(bits), None, 0)
            ob = gdi.SelectObject(hdc, ctypes.c_void_p(bmp))
            sel = bool(it.get("sel"))
            gdi.SetTextColor(ctypes.c_void_p(hdc), user.GetSysColor(14 if sel else 8))     # COLOR_HIGHLIGHTTEXT / COLOR_WINDOWTEXT
            gdi.SetBkColor(ctypes.c_void_p(hdc), user.GetSysColor(13 if sel else 5))       # COLOR_HIGHLIGHT / COLOR_WINDOW
            rc = RECT(0, 0, W, H)
            gdi.ExtTextOutW(ctypes.c_void_p(hdc), 2, Y, 2, ctypes.byref(rc), t, len(t), None)   # ETO_OPAQUE
            if sel: user.DrawFocusRect(ctypes.c_void_p(hdc), ctypes.byref(rc))
            gdi.GdiFlush()
            raw = ctypes.string_at(bits, W * H * 4)
            out.append({"w": W, "h": H, "bgra": base64.b64encode(raw).decode()})
            gdi.SelectObject(hdc, ctypes.c_void_p(ob)); gdi.DeleteObject(ctypes.c_void_p(bmp)); gdi.SelectObject(hdc, ctypes.c_void_p(of))
    finally:
        gdi.DeleteDC(ctypes.c_void_p(hdc)); gdi.DeleteObject(ctypes.c_void_p(bfont))
    return {"items": out}

def panetext(inp):
    """The harmonic panes (Single Latitude, All Latitudes, Table of Conversions, Grid Polar Squares) are painted by GPA4 with
    TabbedTextOutA in the DC's default font (SYSTEM_FONT, TA_BASELINE, black on white). Drawn here with the same calls.
    inp: {"ops": [{"x", "y", "s", "tabs", "org"}]} -> {"w", "h", "bits": base64 1-bit rows, MSB first, 1 = ink}"""
    if not _ok: return {"error": "pane text needs Windows GDI"}
    import base64
    user = ctypes.windll.user32
    user.TabbedTextOutA.restype = ctypes.c_long
    user.TabbedTextOutA.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_void_p, ctypes.c_int]
    user.GetTabbedTextExtentA.restype = ctypes.c_uint32
    user.GetTabbedTextExtentA.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_void_p]
    class BMIH(ctypes.Structure):
        _fields_ = [("size", ctypes.c_uint32), ("w", ctypes.c_long), ("h", ctypes.c_long), ("planes", ctypes.c_uint16), ("bpp", ctypes.c_uint16),
                    ("comp", ctypes.c_uint32), ("isz", ctypes.c_uint32), ("xp", ctypes.c_long), ("yp", ctypes.c_long), ("cu", ctypes.c_uint32), ("ci", ctypes.c_uint32)]
    gdi.GetStockObject.restype = ctypes.c_void_p
    gdi.CreateDIBSection.restype = ctypes.c_void_p
    gdi.CreateDIBSection.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint, ctypes.POINTER(ctypes.c_void_p), ctypes.c_void_p, ctypes.c_uint32]
    ops = []
    for o in inp.get("ops") or []:
        b = str(o.get("s") or "").encode("cp1252", "replace"); t = [int(v) for v in (o.get("tabs") or [])]
        ops.append((int(o.get("x", 0)), int(o.get("y", 0)), b, (ctypes.c_int * max(1, len(t)))(*t), len(t), int(o.get("org", 0))))
    hdc = gdi.CreateCompatibleDC(None)
    try:
        gdi.SelectObject(hdc, ctypes.c_void_p(gdi.GetStockObject(13)))                  # SYSTEM_FONT
        tm = _TM(); gdi.GetTextMetricsW(ctypes.c_void_p(hdc), ctypes.byref(tm))
        W = 1; H = 1
        for x, y, b, arr, n, org in ops:
            ext = user.GetTabbedTextExtentA(ctypes.c_void_p(hdc), b, len(b), n, arr if n else None)
            W = max(W, org + (ext & 0xffff) + (x - org) + 16); H = max(H, y + tm.desc + 16)
        bi = BMIH(ctypes.sizeof(BMIH), W, -H, 1, 32, 0, 0, 0, 0, 0, 0); bits = ctypes.c_void_p()
        bmp = gdi.CreateDIBSection(hdc, ctypes.byref(bi), 0, ctypes.byref(bits), None, 0)
        ob = gdi.SelectObject(hdc, ctypes.c_void_p(bmp))
        gdi.PatBlt(ctypes.c_void_p(hdc), 0, 0, W, H, 0x00FF0062)                         # WHITENESS
        gdi.SetTextColor(ctypes.c_void_p(hdc), 0); gdi.SetBkColor(ctypes.c_void_p(hdc), 0xFFFFFF)
        gdi.SetTextAlign(ctypes.c_void_p(hdc), 24)                                      # TA_BASELINE
        for x, y, b, arr, n, org in ops:
            user.TabbedTextOutA(ctypes.c_void_p(hdc), x, y, b, len(b), n, arr if n else None, org)
        gdi.GdiFlush()
        raw = ctypes.string_at(bits, W * H * 4)
        gdi.SelectObject(hdc, ctypes.c_void_p(ob)); gdi.DeleteObject(ctypes.c_void_p(bmp))
    finally:
        gdi.DeleteDC(ctypes.c_void_p(hdc))
    rb = (W + 7) // 8; pad = b"0" * (rb * 8 - W); ink = bytes(49 if v < 128 else 48 for v in range(256))
    blue = raw[0::4].translate(ink); out = bytearray()
    for yy in range(H):
        out += int(blue[yy * W:(yy + 1) * W] + pad, 2).to_bytes(rb, "big")
    return {"w": W, "h": H, "bits": base64.b64encode(bytes(out)).decode()}

def sysicon(inp):
    """The message boxes' icon as Windows itself draws it (LoadIcon IDI_WARNING, DrawIconEx 32 x 32 on the white message area).
    -> {"w": 32, "h": 32, "bgra": base64 rows top-down}"""
    if not _ok: return {"error": "icons need Windows"}
    import base64
    user = ctypes.windll.user32
    user.LoadIconW.restype = ctypes.c_void_p; user.LoadIconW.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    user.DrawIconEx.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_uint, ctypes.c_void_p, ctypes.c_uint]
    class BMIH(ctypes.Structure):
        _fields_ = [("size", ctypes.c_uint32), ("w", ctypes.c_long), ("h", ctypes.c_long), ("planes", ctypes.c_uint16), ("bpp", ctypes.c_uint16),
                    ("comp", ctypes.c_uint32), ("isz", ctypes.c_uint32), ("xp", ctypes.c_long), ("yp", ctypes.c_long), ("cu", ctypes.c_uint32), ("ci", ctypes.c_uint32)]
    gdi.CreateDIBSection.restype = ctypes.c_void_p
    gdi.CreateDIBSection.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint, ctypes.POINTER(ctypes.c_void_p), ctypes.c_void_p, ctypes.c_uint32]
    ico = user.LoadIconW(None, ctypes.c_void_p({"question": 32514, "error": 32513, "info": 32516}.get(inp.get("kind"), 32515)))
    hdc = gdi.CreateCompatibleDC(None)
    try:
        bi = BMIH(ctypes.sizeof(BMIH), 32, -32, 1, 32, 0, 0, 0, 0, 0, 0); bits = ctypes.c_void_p()
        bmp = gdi.CreateDIBSection(hdc, ctypes.byref(bi), 0, ctypes.byref(bits), None, 0)
        ob = gdi.SelectObject(hdc, ctypes.c_void_p(bmp))
        gdi.PatBlt(ctypes.c_void_p(hdc), 0, 0, 32, 32, 0x00FF0062)                    # WHITENESS
        user.DrawIconEx(hdc, 0, 0, ico, 32, 32, 0, None, 3)                          # DI_NORMAL
        gdi.GdiFlush(); raw = ctypes.string_at(bits, 32 * 32 * 4)
        gdi.SelectObject(hdc, ctypes.c_void_p(ob)); gdi.DeleteObject(ctypes.c_void_p(bmp))
    finally:
        gdi.DeleteDC(ctypes.c_void_p(hdc))
    widths = []
    if inp.get("lines"):                                                             # text widths in the message font (NONCLIENTMETRICS lfMessageFont)
        class LOGFONTW(ctypes.Structure):
            _fields_ = [("h", ctypes.c_long), ("w", ctypes.c_long), ("esc", ctypes.c_long), ("ori", ctypes.c_long), ("wt", ctypes.c_long),
                        ("it", ctypes.c_byte), ("un", ctypes.c_byte), ("so", ctypes.c_byte), ("cs", ctypes.c_byte), ("op", ctypes.c_byte),
                        ("cp", ctypes.c_byte), ("q", ctypes.c_byte), ("pf", ctypes.c_byte), ("face", ctypes.c_wchar * 32)]
        class NCM(ctypes.Structure):
            _fields_ = [("size", ctypes.c_uint), ("bw", ctypes.c_int), ("sw", ctypes.c_int), ("sh", ctypes.c_int), ("cw", ctypes.c_int), ("ch", ctypes.c_int),
                        ("cap", LOGFONTW), ("smw", ctypes.c_int), ("smh", ctypes.c_int), ("smcap", LOGFONTW), ("mw", ctypes.c_int), ("mh", ctypes.c_int),
                        ("menu", LOGFONTW), ("status", LOGFONTW), ("msg", LOGFONTW), ("pad", ctypes.c_int)]
        ncm = NCM(); ncm.size = ctypes.sizeof(NCM)
        user.SystemParametersInfoW(0x29, ncm.size, ctypes.byref(ncm), 0)               # SPI_GETNONCLIENTMETRICS
        if ncm.msg.h == -12: ncm.msg.h = -11                                           # MessageBox in a DPI-unaware program (like GPA4) uses the message face at -11
        gdi.CreateFontIndirectW.restype = ctypes.c_void_p
        if inp.get("render") and ctypes.windll.user32.SystemParametersInfoW(0x200C, 0, ctypes.byref(ctypes.c_uint()), 0):
            q = ctypes.c_uint(); ctypes.windll.user32.SystemParametersInfoW(0x200C, 0, ctypes.byref(q), 0)
            if q.value == 2: ncm.msg.q = 5                                       # ClearType on (SPI_GETFONTSMOOTHINGTYPE): draw with CLEARTYPE_QUALITY like the screen
        f = gdi.CreateFontIndirectW(ctypes.byref(ncm.msg)); dc2 = gdi.CreateCompatibleDC(None)
        try:
            gdi.SelectObject(dc2, ctypes.c_void_p(f))
            for t in inp["lines"]:
                t = str(t); sz = _SZ(); gdi.GetTextExtentPoint32W(ctypes.c_void_p(dc2), t, len(t), ctypes.byref(sz)); widths.append(sz.cx)
            if inp.get("render"):                                                    # each line drawn by Windows in that font (black on white)
                tm = _TM(); gdi.GetTextMetricsW(ctypes.c_void_p(dc2), ctypes.byref(tm)); imgs = []
                for t, w in zip(inp["lines"], widths):
                    t = str(t); W = max(1, w + 2); H = tm.h
                    bi2 = BMIH(ctypes.sizeof(BMIH), W, -H, 1, 32, 0, 0, 0, 0, 0, 0); bits2 = ctypes.c_void_p()
                    bmp2 = gdi.CreateDIBSection(dc2, ctypes.byref(bi2), 0, ctypes.byref(bits2), None, 0)
                    ob2 = gdi.SelectObject(dc2, ctypes.c_void_p(bmp2))
                    gdi.PatBlt(ctypes.c_void_p(dc2), 0, 0, W, H, 0x00FF0062)
                    gdi.SetTextColor(ctypes.c_void_p(dc2), 0); gdi.SetBkMode(ctypes.c_void_p(dc2), 1)
                    gdi.TextOutW(ctypes.c_void_p(dc2), 0, 0, t, len(t)); gdi.GdiFlush()
                    imgs.append({"w": W, "h": H, "bgra": base64.b64encode(ctypes.string_at(bits2, W * H * 4)).decode()})
                    gdi.SelectObject(dc2, ctypes.c_void_p(ob2)); gdi.DeleteObject(ctypes.c_void_p(bmp2))
        finally:
            gdi.DeleteDC(ctypes.c_void_p(dc2)); gdi.DeleteObject(ctypes.c_void_p(f))
    out = {"w": 32, "h": 32, "bgra": base64.b64encode(raw).decode(), "widths": widths}
    if inp.get("render") and inp.get("lines"): out["lines"] = imgs
    return out

def ttfonts(inp):
    """The font lists of GPA4's Add Text Label, Label Grid Points and Annotate dialogs (0x43dd00, 0x416210, 0x402b90):
    EnumFontFamiliesA(DC, NULL) whose callbacks (0x416270, 0x402bf0) add the face name of every TRUETYPE_FONTTYPE family
    to a sorted (LBS_SORT / CBS_SORT) ANSI list. The names go into a hidden sorted ANSI list box, so Windows orders them
    exactly as in those dialogs. -> {"fonts": [...]}"""
    if not _ok: return {"error": "the font list needs Windows"}
    user = ctypes.windll.user32
    names = []
    PROC = ctypes.WINFUNCTYPE(ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint32, ctypes.c_void_p)
    def cb(lf, tm, ftype, lp):
        if ftype & 4: names.append(ctypes.string_at(lf + 28, 32).split(b"\0")[0])   # ENUMLOGFONTA.elfLogFont.lfFaceName
        return 1
    proc = PROC(cb)
    gdi.EnumFontFamiliesA.argtypes = [ctypes.c_void_p, ctypes.c_char_p, PROC, ctypes.c_void_p]
    user.GetDC.restype = ctypes.c_void_p; user.ReleaseDC.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    dc = user.GetDC(None)
    try: gdi.EnumFontFamiliesA(dc, None, proc, None)
    finally: user.ReleaseDC(None, dc)
    user.CreateWindowExA.restype = ctypes.c_void_p
    user.CreateWindowExA.argtypes = [ctypes.c_uint32, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_uint32, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                     ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
    user.SendMessageA.restype = ctypes.c_ssize_t; user.SendMessageA.argtypes = [ctypes.c_void_p, ctypes.c_uint, ctypes.c_size_t, ctypes.c_void_p]
    user.DestroyWindow.argtypes = [ctypes.c_void_p]
    lb = user.CreateWindowExA(0, b"LISTBOX", None, 0x0002 | 0x0040, 0, 0, 0, 0, None, None, None, None)   # LBS_SORT | LBS_HASSTRINGS, never shown
    if not lb: return {"error": "list box unavailable"}
    try:
        for n in names: user.SendMessageA(lb, 0x0180, 0, ctypes.c_char_p(n))                          # LB_ADDSTRING
        out = []
        for i in range(user.SendMessageA(lb, 0x018B, 0, None)):                                       # LB_GETCOUNT
            b = ctypes.create_string_buffer(user.SendMessageA(lb, 0x018A, i, None) + 1)              # LB_GETTEXTLEN
            user.SendMessageA(lb, 0x0189, i, b); out.append(b.value.decode("mbcs", "replace"))     # LB_GETTEXT
    finally:
        user.DestroyWindow(lb)
    return {"fonts": out}
