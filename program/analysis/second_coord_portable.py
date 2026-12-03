#!/usr/bin/env python3
# Second Coordinate (U3) finalization — PURE python port of GPA4 fn 0x478bf0.
# Reproduces Bruce Cathie's forward spherical solve + the multi-branch quadrant/hemisphere
# selector, register-exact (x87 64-bit transcendentals, 53-bit basic-op rounding), matching
# his fn 0x478bf0 bit-for-bit.
#
# Register model (same as gc_portable): fsin/fcos/fptan/fpatan leave a 64-bit-mantissa result
# and IGNORE PC=53; every following + - * / rounds to 53-bit.  We keep transcendentals as
# 64-bit Fractions (sin80/cos80/tan80/atan80) and r53f each arithmetic step.
#
# Constants from the disasm:
#   d2r=obj+0x1388, r2d=obj+0x1390, 90, 180, 270, 360, 0.5, 1.0, 1e-8, unit{100:1,200:1/60,300:1/3600}
from fractions import Fraction
import os
import gc_portable as G

d2r = 0.017453292519943295
r2d = 57.29577951308232
r53f = G.r53f
sin80F = G.sin80F; cos80F = G.cos80F; tan80F = G.tan80F; atan80F = G.atan80F
sin80 = G.sin80; cos80 = G.cos80; tan80 = G.tan80

# ---- x87 special values (all FPU exceptions masked, CW 0x027F): x/0 -> +-inf, invalid -> indefinite NaN.
#      Finite values stay exact; non-finite ones are IEEE floats (Fraction op float -> float in Python).
import math as _m
_NAN = -float("nan")
def _sp(x): return isinstance(x, float) and not _m.isfinite(x)
def _F(x): return x if (isinstance(x, Fraction) or _sp(x)) else Fraction(x)
def R(a):                                         # round a (float or Fraction) to 53-bit float
    return a if _sp(a) else r53f(_F(a))
def _div(n, d):                                   # x87 fdiv with exceptions masked
    if _sp(n) or _sp(d) or _F(d) == 0:
        n = float(n); d = float(d)
        if d == 0.0: return _NAN if (n == 0.0 or n != n) else _m.copysign(_m.inf, n)
        r = n / d; return _NAN if (r != r and n == n and d == d) else r
    return _F(n) / _F(d)
_atan80F = atan80F
_PIO2_64 = _atan80F(Fraction(10) ** 300)          # FPATAN(+inf, 1) = pi/2 at 64-bit precision
def atan80F(x):
    if _sp(x): return x if x != x else (_PIO2_64 if x > 0 else -_PIO2_64)
    return _atan80F(_F(x))
_sin80F = sin80F
def sin80F(x): return _NAN if _sp(x) else _sin80F(_F(x))

# ---- FPU compare-flag helpers (st vs mem).  C0 = st<mem, C3 = st==mem; unordered (NaN) sets C0, C2, C3 ----
def _nan(x): x = float(x); return x != x
def _lt(st, mem): return _nan(st) or _nan(mem) or st < mem     # test ah,1  (C0)
def _eq(st, mem): return _nan(st) or _nan(mem) or st == mem    # test ah,0x40 (C3)
def _le(st, mem): return _nan(st) or _nan(mem) or st <= mem    # test ah,0x41 (C0|C3)

_UNIT = {100: 1.0, 200: 0.016666666666666666, 300: 0.0002777777777777778}

def _core(lat1, lon1, dist, brg, unit, f1, f2, pC2lat, pC2lon, pB2, pC2latf, pC2lonf):
    """Faithful port of fn 0x478bf0. lat1/lon1/dist/brg = doubles; unit in {100,200,300};
    f1 in {1=N,2=S}; f2 in {3=E,4=W}.  Returns dict {c2lat,c2lon,bearing2,latf,lonf}.
    The results are written through pointers into the DIALOG's members; any field a branch does not
    write (e.g. longitude/Bearing 2 when brg >= 360) keeps its previous value. `prev` carries those."""
    out = dict(_core.prev) if getattr(_core, "prev", None) else {}
    def setlat(v): out['c2lat'] = v
    def setlon(v): out['c2lon'] = v
    def setb2(v):  out['bearing2'] = v
    def setlatf(v): out['latf'] = v
    def setlonf(v): out['lonf'] = v

    # --- unit conversion of distance -> degrees (0x478bff..0x478c36) ---
    if unit == 100:   D = dist                       # deg: no scale (fld dist)
    elif unit == 200: D = R(_F(dist) * _F(_UNIT[200]))
    elif unit == 300: D = R(_F(dist) * _F(_UNIT[300]))
    else:             D = dist                       # fallback (esp+0x20) — unreachable for our units
    # CL1 = 90 - lat1  (esp+0x10 at head)  [0x478c36]
    colat1_head = R(90.0 - _F(lat1))

    # ===================== brg == 0 branch (0x478c57..) =====================
    # After 0x478c5b: st0 = D (dist-in-deg).  colat1_head at esp+0x10.  b2 = 180 or 0.
    B180 = struct_hi(0x40668000)                     # 180.0
    if brg == 0.0:
        if f1 == 1:                                  # 0x478c57
            # 0x478c63 fcom D vs colat1_head ; test ah,0x41 (D<=colat1_head) ; je 0x478ca6 when D>colat1_head
            if _le(D, colat1_head):                  # 0x478c6e: c2lat = D + lat1
                setlat(R(_F(D) + _F(lat1))); setlon(lon1); setlatf(1); setb2(B180); setlonf(f2)
            else:                                    # 0x478ca6: 90 - (D - colat1_head)
                setlat(R(90.0 - _F(R(_F(D) - _F(colat1_head)))))
                setlon(R(180.0 - _F(lon1))); setlatf(1); setb2(0.0)
                setlonf(4 if f2 == 3 else 3)
            return out
        else:                                        # f1 != 1 (South)  0x478cf0 ; st0 = D
            # fcom D vs lat1 ; test ah,1 (D<lat1) ; je 0x478d20 when D>=lat1
            if _lt(D, _F(lat1)):                      # 0x478cfa: c2lat = lat1 - D ; latf=2
                setlat(R(_F(lat1) - _F(D))); setlon(lon1); setb2(B180); setlatf(2); setlonf(f2)
            else:                                    # 0x478d20 -> jmp 0x478c71: c2lat = D - lat1 ; latf=1
                setlat(R(_F(D) - _F(lat1))); setlon(lon1); setlatf(1); setb2(B180); setlonf(f2)
            return out

    # ===================== brg == 180 branch (0x478d28..) =====================
    # At 0x478d40 fstp st(0) pops colat1_head -> st0 = D.
    if brg == 180.0:
        if f1 == 1:                                  # 0x478d44 ; st0 = D
            # fcom D vs lat1 ; test ah,0x41 (D<=lat1) ; je 0x478d84 when D>lat1
            if _le(D, _F(lat1)):                      # 0x478d4e: c2lat = lat1 - D ; latf=1
                setlat(R(_F(lat1) - _F(D))); setlon(lon1); setb2(0.0); setlatf(1); setlonf(f2)
            else:                                    # 0x478d84: c2lat = D - lat1 ; latf=2 (tail 0x478d9e)
                setlat(R(_F(D) - _F(lat1))); setlon(lon1); setb2(0.0); setlatf(2); setlonf(f2)
            return out
        else:                                        # f1 != 1  0x478db6 ; st0 = D
            # fcom D vs colat1_head ; test ah,0x41 (D<=colat1_head) ; je 0x478df3 when D>colat1_head
            if _le(D, colat1_head):                  # 0x478dc1: c2lat = D + lat1 ; latf=2
                setlat(R(_F(D) + _F(lat1))); setlon(lon1); setb2(0.0); setlatf(2); setlonf(f2)
            else:                                    # 0x478df3: 90-(D-colat1_head) ; latf=2 ; lon=180-lon1
                setlat(R(90.0 - _F(R(_F(D) - _F(colat1_head)))))
                setlon(R(180.0 - _F(lon1))); setb2(B180); setlatf(2)   # b2=180 (0x478e1c)
                setlonf(4 if f2 == 3 else 3)
            return out

    # ===================== general spherical solve (0x478e2e..) =====================
    # effective colatitude CL1
    if f1 == 1:
        CL1 = colat1_head                            # 90 - lat1
    else:
        CL1 = R(_F(lat1) + 90.0)                     # lat1 + 90
    # A = (CL1 - D)/2 * d2r ; B = (CL1 + D)/2 * d2r     (each op 53-bit)
    A = R(_F(R(_F(R(_F(CL1) - _F(D))) * Fraction(1, 2))) * _F(d2r))
    B = R(_F(R(_F(R(_F(CL1) + _F(D))) * Fraction(1, 2))) * _F(d2r))
    # hb = (brg/2)*d2r ; cot = 1/tan(hb)
    hb = R(_F(R(_F(brg) * Fraction(1, 2))) * _F(d2r))
    cot = R(_div(1, tan80(hb)))
    # P = atan( cos(A)/cos(B) * cot )
    invcosB = R(_div(1, cos80(B)))
    pP = R(_F(invcosB) * cos80(A)); pP = R(_F(pP) * _F(cot))
    P = atan80F(_F(pP))
    # Q = atan( sin(A)/sin(B) * cot )
    invsinB = R(_div(1, sin80(B)))
    pQ = R(_F(invsinB) * sin80(A)); pQ = R(_F(pQ) * _F(cot))
    Q = atan80F(_F(pQ))
    # colat2 = (P+Q)*r2d ; dLon = (P-Q)*r2d
    colat2 = R(_F(R(Q + P)) * _F(r2d))               # esp+0x10
    dLon   = R(_F(R(P - Q)) * _F(r2d))               # esp+0x18 (signed)
    # V = |2R2*r2d| where R2 = atan( tan(A)*sin(P)/sin(Q) )
    # x87 order: fsin Q -> sinQ ; fdivr 1 -> 1/sinQ ; fxch ; fsin P -> sinP ; fmulp -> sinP*(1/sinQ)
    invsinQ = R(_div(1, sin80F(Q)))
    spsQ = R(sin80F(P) * _F(invsinQ))
    R2arg = R(_F(spsQ) * tan80(A))
    R2 = atan80F(_F(R2arg))
    V = abs(R(_F(R(R2 + R2)) * _F(r2d)))             # |2R2*r2d|
    absCL1 = abs(CL1)
    Gval = abs(R(_F(V) - _F(absCL1)))                # ||V|-|CL1||
    if _lt(Gval, 1e-08): Gval = 0.0
    absdLon = abs(dLon)                              # esp+8

    # ---- latitude / latf selector (0x478f31..0x478fc4). V=colat2mag, brg drives N/S ----
    def north(): setlat(R(90.0 - _F(V))); setlatf(1)
    def south(): setlat(R(_F(V) - 90.0)); setlatf(2)
    if (brg > 270.0) or (brg < 90.0):                # 0x478fab region
        if f1 == 1:
            north()
        else:
            if _lt(Gval, _F(lat1)):  south()         # G<lat1 -> 0x478f77
            else:                    north()         # 0x478f94
    else:                                            # 90<=brg<=270  (0x478f70 main)
        if f1 == 2:
            south()
        else:
            # 0x478f8a: fcomp Gval vs lat1 ; C0=Gval<lat1 ; je 0x478f77(South) when Gval>=lat1
            if _lt(Gval, _F(lat1)):  north()         # Gval<lat1 -> 0x478f94 North
            else:                    south()         # Gval>=lat1 -> 0x478f77 South
    c2lat = out['c2lat']

    # ---- longitude / lonf selector (0x478fc4..0x4790f4). KEYED ON brg (st0 at join). ----
    # fcom brg,0 (dead: brg>=0) ; fcom brg,180 : brg<180 -> [f2==4] block; brg>=180 -> 0x47906f block.
    if brg < 0.0:                                     # 0x479066 (unreachable for brg>=0)
        pass
    elif brg < 180.0:                                 # 0x478fe9 block
        _lon_block_lt180(f2, absdLon, lon1, setlon, setlonf, out)
    else:                                             # brg>=180 -> 0x47906f block (guarded by brg<360)
        _lon_block_ge180(f2, absdLon, lon1, brg, setlon, setlonf, out)

    # ---- cleanup: zero lat/lon when SIGNED value < 1e-8 (0x4790f4..0x47911e; fcomp C0=val<1e-8) ----
    if _lt(out.get('c2lat', 0.0), 1e-08): out['c2lat'] = 0.0; c2lat = 0.0
    if _lt(out.get('c2lon', 0.0), 1e-08): out['c2lon'] = 0.0

    # ---- bearing2 selector (0x47911e..0x4792e8) ----
    _bearing2(lat1, out['c2lat'], colat2, brg, setb2, out)
    return out


def struct_hi(hi32):
    import struct
    return struct.unpack('<d', struct.pack('<II', 0, hi32))[0]


def _lon_block_lt180(f2, absdLon, lon1, setlon, setlonf, out):
    # 0x478fe9: cmp f2,4 ; jne 0x479022
    if f2 == 4:
        # fcom |dLon| vs lon1 ; test ah,1 -> je 0x479014 (|dLon| >= lon1)
        if _lt(absdLon, _F(lon1)):                   # |dLon| < lon1  -> 0x478ffd
            setlon(R(_F(lon1) - _F(absdLon))); setlonf(4); return
        else:                                        # 0x479014
            setlon(R(_F(absdLon) - _F(lon1))); setlonf(3); return
    else:
        # t = 180 - lon1 ; fcom |dLon| vs t ; je 0x479048 when |dLon| >= t
        t = R(180.0 - _F(lon1))
        if _lt(absdLon, _F(t)):                       # |dLon| < t -> 0x479038
            setlon(R(_F(absdLon) + _F(lon1))); setlonf(3); return
        else:                                        # |dLon| >= t -> 0x479048
            setlon(R(_F(R(180.0 - _F(R(_F(absdLon) - _F(t)))))) ); setlonf(4); return


def _lon_block_ge180(f2, absdLon, lon1, brg, setlon, setlonf, out):
    # reached when brg >= 180.  0x47906f: fcom brg vs 360 ; test ah,1 je 0x4790f4 (brg>=360 skip)
    if not _lt(brg, 360.0):
        return                                        # brg >= 360 -> skip lon (leave unset)
    # 0x47907c: cmp f2,3 ; jne 0x4790af
    if f2 == 3:
        # fcom |dLon| vs lon1 ; test ah,1 je 0x47909b (|dLon| >= lon1)
        if _lt(absdLon, _F(lon1)):                    # 0x479090
            setlon(R(_F(lon1) - _F(absdLon))); setlonf(3); return
        else:                                         # 0x47909b
            setlon(R(_F(absdLon) - _F(lon1))); setlonf(4); return
    else:
        t = R(180.0 - _F(lon1))
        if _lt(absdLon, _F(t)):                       # 0x4790c5
            setlon(R(_F(absdLon) + _F(lon1))); setlonf(4); return
        else:                                         # 0x4790db
            setlon(R(180.0 - _F(R(_F(absdLon) - _F(t))))); setlonf(3); return


def _bearing2(lat1, c2lat, colat2, brg, setb2, out):
    # KEYED ON brg (st0 at 0x4790f4 join).  d=|lat1-c2lat|, cc=|colat2|.
    # 0x47911e: d = |lat1 - c2lat| (esp+0x20)
    d = abs(R(_F(lat1) - _F(c2lat)))
    cc = abs(colat2)
    if _lt(d, 1e-08):                                 # d < 1e-8  -> 0x479136 (compares brg vs 90)
        if _lt(brg, 90.0):                            # 0x479143: 360 - colat2
            setb2(R(360.0 - _F(colat2)))
        else:                                         # 0x479159: |colat2|
            setb2(cc)
        return
    # d >= 1e-8 : quadrant on brg  (0x47916b..)
    if _eq(brg, 90.0):   setb2(colat2); return        # 0x479178: b2 = colat2
    if _eq(brg, 270.0):  setb2(cc); return            # 0x479197: b2 = |colat2|
    if _lt(brg, 90.0):                                # 0x4791ab->fall (brg>0) & 0x4791b8 (brg<90): quadrant I
        if _lt(d, 1.0):                               # 0x4791de: 360-|colat2|
            setb2(R(360.0 - _F(cc))); return
        elif _lt(cc, 90.0):                           # 0x4791fd: |colat2|+180
            setb2(R(_F(cc) + 180.0)); return
        else:                                         # 0x47920f: 360-|colat2|
            setb2(R(360.0 - _F(cc))); return
    if _lt(brg, 180.0):                               # 0x47923f (90<brg<180): 360-|colat2|
        setb2(R(360.0 - _F(cc))); return
    if _lt(brg, 270.0):                               # 0x479273 (180<brg<270): |colat2|
        setb2(cc); return
    if _lt(brg, 360.0):                               # 0x4792a1 (270<brg<360): quadrant IV
        if _lt(d, 1.0):                               # 0x4792b8: |colat2|
            setb2(cc); return
        elif _lt(cc, 90.0):                           # 0x4792d5: 180-|colat2|
            setb2(R(180.0 - _F(cc))); return
        else:                                         # 0x479203: |colat2| (fadd skipped)
            setb2(cc); return
    # brg >= 360 -> b2 unchanged (leave prior)
    return


# ---------------- public API matching E.second_coordinate ----------------
from portable_fmt import fmtU as _fmtU

def _revival_fixes(o, la1, lo1, dist, brg, unit, f1, f2):
    """REVIVAL FIXES for errors proven on the live original's Second Coordinate:
    1. Some trips land in the wrong place -- about 1 in 4 from a southern start, and some trips longer than
       90 deg from any start (the original's own Great Circle then measures a different distance than was
       typed). A result is accepted only when Bruce's Great Circle (with its own bearing fix) confirms the
       typed distance and bearing; otherwise the trip is solved as its mirror image across the equator
       (northern starts of up to 90 deg are always right) or as two half-trips, and checked the same way.
    2. Bearing 2 is sometimes mirrored; it is set to Bearing 1 of the trip back (fixed Great Circle).
    Results the original already gets right keep their exact digits."""
    import gc_all_branches as _gcb
    keys = ('c2lat', 'c2lon', 'bearing2', 'latf', 'lonf')
    ok_dict = lambda c: c is not None and all(k in c and c[k] == c[k] for k in keys)
    if not ok_dict(o):
        return o
    D = dist if unit == 100 else R(_F(dist) * _F(_UNIT[unit]))     # distance in degrees, as fn 0x478bf0 converts it

    def gc_ok(c, la, lo, fa, fb, d, b):
        if not (abs(float(c['c2lat'])) <= 90.0 and abs(float(c['c2lon'])) <= 180.0):
            return False                 # e.g. the original's 101 deg S for a trip due south across the pole
        raw = _gcb._raw(la, lo, float(c['c2lat']), float(c['c2lon']), fa, fb, c['latf'], c['lonf'])
        dd = abs(float(raw[0]))
        if dd != dd or abs(dd - d) > 1e-7:
            return False
        if d < 1e-9 or d > 179.9:
            return True
        b1 = _gcb.bearing1_fixed(la, lo, float(c['c2lat']), float(c['c2lon']), fa, fb, c['latf'], c['lonf'])
        return b1 == b1 and _gcb._angdiff(b1, b) < 1e-7

    def core(la, lo, d, b, fa, fb):
        _core.prev = None
        c = _core(la, lo, d, b, 100, fa, fb, None, None, None, None, None)
        return c if ok_dict(c) else None

    def solve(la, lo, fa, fb, d, b, depth):
        c = core(la, lo, d, b, fa, fb)
        if c is not None and gc_ok(c, la, lo, fa, fb, d, b):
            return c
        if fa == 2:
            mb = R(_F(180.0) - _F(b)) if b <= 180.0 else R(_F(540.0) - _F(b))
            m = core(la, lo, d, mb, 1, fb)
            if m is not None:
                m = dict(m); m['latf'] = 2 if m['latf'] == 1 else 1
                if gc_ok(m, la, lo, fa, fb, d, b):
                    return m
        if depth < 6 and d > 1e-6:
            h = R(_F(d) * _F(0.5))
            m1 = solve(la, lo, fa, fb, h, b, depth + 1)
            if m1 is not None:
                back = _gcb.bearing1_fixed(float(m1['c2lat']), float(m1['c2lon']), la, lo, m1['latf'], m1['lonf'], fa, fb)
                if back == back:
                    fwd = R(_F(back) + _F(180.0)); fwd = R(_F(fwd) - _F(360.0)) if fwd >= 360.0 else fwd
                    m2 = solve(float(m1['c2lat']), float(m1['c2lon']), m1['latf'], m1['lonf'], h, fwd, depth + 1)
                    if m2 is not None and gc_ok(m2, la, lo, fa, fb, d, b):
                        return m2
        return None

    o = dict(o)
    if not gc_ok(o, la1, lo1, f1, f2, D, brg):
        s = solve(la1, lo1, f1, f2, D, brg, 0)
        if s is not None:
            o['c2lat'] = s['c2lat']; o['c2lon'] = s['c2lon']; o['latf'] = s['latf']; o['lonf'] = s['lonf']
    ref = _gcb.bearing1_fixed(float(o['c2lat']), float(o['c2lon']), la1, lo1, o['latf'], o['lonf'], f1, f2)
    if ref == ref and _gcb._angdiff(o['bearing2'], ref) >= 1e-7:
        o['bearing2'] = ref
    return o

def second_coordinate(inp):
    la1 = float(inp.get("lat1") or 0); lo1 = float(inp.get("lon1") or 0)
    dist = float(inp.get("dist") or 0); brg = float(inp.get("brg") or 0)
    unit = {"0": 100, "1": 200, "2": 300}.get(str(inp.get("unit", "0")), 100)
    f1 = 1 if inp.get("ns1") == "N" else 2
    f2 = 3 if inp.get("ew1") == "E" else 4
    pv = inp.get("prev") or {}             # the dialog's previous results (fields fn 0x478bf0 may leave untouched)
    _core.prev = {k: (float("nan") if pv.get(k) is None else float(pv[k])) if k not in ("latf", "lonf") else int(pv.get(k) or 0)
                  for k in ("c2lat", "c2lon", "bearing2", "latf", "lonf") if k in pv}
    try:
        o = _core(la1, lo1, dist, brg, unit, f1, f2, None, None, None, None, None)
    finally:
        _core.prev = None
    if brg == brg and 0.0 <= brg < 360.0 and dist > 0.0:
        o = _revival_fixes(o, la1, lo1, dist, brg, unit, f1, f2)
    c2lat = o.get('c2lat', 0.0); c2lon = o.get('c2lon', 0.0)
    b2 = o.get('bearing2', 0.0); latf = o.get('latf', 1); lonf = o.get('lonf', 3)
    coord2 = (_fmtU(c2lat) + "° " + ("N" if latf == 1 else "S") + " Lat     "
              + _fmtU(c2lon) + "° " + ("E" if lonf == 3 else "W") + " Long")
    raw = {k: (None if (isinstance(v, float) and v != v) else v) for k, v in
           (("c2lat", c2lat), ("c2lon", c2lon), ("bearing2", b2), ("latf", latf), ("lonf", lonf))}
    return {"c2": coord2, "b2": _fmtU(b2) + "°", "raw": raw}
