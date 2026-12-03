#!/usr/bin/env python3
# GREAT CIRCLE (U2) — PORTABLE, ALL hemisphere / apex / special branches.
# Reverse-engineered instruction-by-instruction from fn 0x4785a0 (base 0x400000).
#
# What this file gives you:
#   great_circle(inp)  -> the same dict shape as Modern-Rebuild/gpa_engine.great_circle
#                         (keys dd/dm/ds/cd/cm/cs/diff/sum/b1/b2), FULLY PORTABLE
#                         (pure Python: gc_portable x87-register model + portable_fmt).
#
# CORE (0x47893a apex1 / 0x478a72 apex2), verbatim from the disasm:
#   colat build:  cl = (90 - lat) if NS==N else (lat + 90)
#   dlon build (E=3 W=4):  WW: lon1-lon2 ; WE: lon1+lon2 ; EW: (180-lon1)+(180-lon2) ; EE: lon2-lon1
#   apex select:  ap = 2 if cl1 <= cl2 else 1     (fcom cl1 vs cl2 @0x47885a etc.)
#   hd = (cl1-cl2) if ap==1 else (cl2-cl1)        (apex1 st0-other ; apex2 other-st0)
#   hs = cl1+cl2
#   Napier chain (identical in both apex branches):
#       hdR = hd*0.5*d2r ; hsR = hs*0.5*d2r ; cot = 1/tan(dlon*0.5*d2r)
#       P = atan( (1/cos hsR)*cos(hdR)*cot )
#       Q = atan( (1/sin hsR)*sin(hdR)*cot )
#       D = atan( (1/sin Q)*sin(P)*tan(hdR) )
#       Distance(deg) = 2D * r2d
#   BEARINGS DIFFER BY APEX:
#     APEX1 (0x4789f1):  B1 = (P-Q)*r2d ; if B1<0: B1+=180
#                        b2abs = |(Q+P)*r2d|
#                        B2 = (360-b2abs) if (|lat1-lat2|<1 or b2abs>90) else (b2abs+180)
#     APEX2 (0x478b02):  B1 = (Q+P)*r2d ; if B1<0: B1+=180          <-- SUM, not diff
#                        d = (P-Q)*r2d
#                        B2 = (|d|+180) if d<0 else (360-d)          <-- diff, different rule
#   TAIL (0x478b8e, both apexes identical):
#       Chord(deg) = 2*sin(Dist*0.5*d2r)*3437.74677*(1/60)
#       Difference(min) = Dist*60 - Chord*60
#       Sum(min) = 2*(Dist*60)                                       (GPA4's own 2*GC "bug", reproduced)
#
# SPECIAL BRANCHES (exact-equality edges; measure-zero under random float inputs but implemented for completeness):
#   lat1==lat2 & NS1==NS2 (0x4785d2): same-parallel — distance via 2*asin(sin(colat)*sin(dlon/2)); hardcoded bearings.
#   NS1==NS2 & lon1+lon2==180 (0x4786f6): meridian-crossing pole case; Distance=(90-lat1)+(90-lat2) linear, bearings 0/0 or 0/90.
#   lon1==lon2 & EW1==EW2 (0x478771): same meridian — Distance=|cl1-cl2| type, bearings 0/180 pattern.
import os, struct
from fractions import Fraction
from gc_portable import (r53f, sin80F, cos80F, tan80F, atan80F)
from portable_fmt import fmtU as _fmtU
import portable_ciacos as _pc

d2r = 0.017453292519943295
r2d = 57.29577951308232
HALF = 0.5; ONE = 1.0; C180 = 180.0; C360 = 360.0; C90 = 90.0; C60 = 60.0
INV60 = 0.016666666666666666
R_TRUNC = 3437.74677

# ---- x87 special values. GPA4 runs with all FPU exceptions masked (CW 0x027F): x/0 gives +-inf,
#      invalid ops (inf*0, inf-inf, fsin(inf), asin(>1)) give the "indefinite" NaN (sign bit set).
#      Finite values stay exact (Fraction / 53-bit float); only non-finite ones use IEEE floats.
import math as _m
_NAN = -float("nan")                                 # x87 indefinite (negative quiet NaN)
def _sp(x): return isinstance(x, float) and not _m.isfinite(x)
def _ieee(op, a, b):
    a = float(a); b = float(b)
    if op == "/":
        if b == 0.0:
            return _NAN if (a == 0.0 or a != a) else _m.copysign(_m.inf, a)
        r = a / b
    else:
        r = a * b if op == "*" else (a + b if op == "+" else a - b)
    return _NAN if (r != r and a == a and b == b) else r
def _F(x): return x if (isinstance(x, Fraction) or _sp(x)) else Fraction(x)
def _c0lt(x, v):                                    # fcom + 'test ah,1': C0 is also set when unordered (NaN)
    x = float(x); return x != x or x < v
def mul(a, b): return _ieee("*", a, b) if (_sp(a) or _sp(b)) else r53f(_F(a) * _F(b))
def add(a, b): return _ieee("+", a, b) if (_sp(a) or _sp(b)) else r53f(_F(a) + _F(b))
def sub(a, b): return _ieee("-", a, b) if (_sp(a) or _sp(b)) else r53f(_F(a) - _F(b))
def divr(num, den):
    if _sp(num) or _sp(den) or _F(den) == 0: return _ieee("/", num, den)
    return r53f(_F(num) / _F(den))
_sin80F, _cos80F, _tan80F, _atan80F = sin80F, cos80F, tan80F, atan80F
_PIO2_64 = _atan80F(Fraction(10) ** 300)            # FPATAN(+inf, 1) = pi/2 at 64-bit precision
def sin80F(x): return _NAN if _sp(x) else _sin80F(_F(x))
def cos80F(x): return _NAN if _sp(x) else _cos80F(_F(x))
def tan80F(x): return _NAN if _sp(x) else _tan80F(_F(x))
def atan80F(x):
    if _sp(x): return x if x != x else (_PIO2_64 if x > 0 else -_PIO2_64)
    return _atan80F(_F(x))

_FL = {"N": 1, "S": 2, "E": 3, "W": 4}

# ---------------------------------------------------------------- portable Napier core (apex sign from caller)
def _core(hsum_deg, hd_deg, dlon, lat1, lat2, apex):
    """Napier chain + apex-correct bearing post-proc. Returns (Distance_deg, Chord_deg, B1, B2, Diff_min, Sum_min).
       hsum_deg = cl1+cl2 ; hd_deg = signed half-difference numerator (cl1-cl2 apex1 / cl2-cl1 apex2)."""
    hd = mul(mul(hd_deg, HALF), d2r)                 # hd*0.5*d2r   [esp+0x18]
    hs = mul(mul(hsum_deg, HALF), d2r)               # hs*0.5*d2r   [esp+0x10]
    targ = mul(mul(dlon, HALF), d2r)
    cot = divr(ONE, tan80F(_F(targ)))                # 1/tan(dlon/2)

    sec_hs = divr(ONE, cos80F(_F(hs)))
    Pnum = mul(mul(sec_hs, cos80F(_F(hd))), cot)
    P = atan80F(_F(Pnum))

    csc_hs = divr(ONE, sin80F(_F(hs)))
    Qnum = mul(mul(csc_hs, sin80F(_F(hd))), cot)
    Q = atan80F(_F(Qnum))

    csc_Q = divr(ONE, sin80F(_F(Q)))
    Dnum = mul(mul(csc_Q, sin80F(_F(P))), tan80F(_F(hd)))
    D = atan80F(_F(Dnum))

    Distance = mul(add(D, D), r2d)                   # 2D * r2d

    diff_r = mul(sub(P, Q), r2d)                     # (P-Q)*r2d
    sum_r  = mul(add(Q, P), r2d)                     # (Q+P)*r2d

    if apex == 1:
        # B1 = (P-Q)*r2d ; +180 if <0
        B1 = add(diff_r, C180) if _c0lt(diff_r, 0) else diff_r
        b2abs = abs(sum_r)
        dlat = abs(sub(lat1, lat2))
        if _c0lt(dlat, 1) or float(b2abs) > 90:
            B2 = sub(C360, b2abs)
        else:
            B2 = add(b2abs, C180)
    else:
        # APEX2 (0x478b02): B1 uses the SUM, B2 uses the DIFFERENCE
        B1 = add(sum_r, C180) if _c0lt(sum_r, 0) else sum_r
        if _c0lt(diff_r, 0):
            B2 = add(abs(diff_r), C180)
        else:
            B2 = sub(C360, diff_r)

    # tail (identical both apexes)
    Chord, Diff, Summ = _tail(Distance)
    return Distance, Chord, B1, B2, Diff, Summ

def _tail(Distance):
    """Shared tail 0x478b8e: chord from the (signed) distance, then Difference and Sum."""
    csrc = mul(mul(Distance, HALF), d2r)
    Chord = mul(sin80F(_F(csrc)), R_TRUNC)
    Chord = add(Chord, Chord)
    Chord = mul(Chord, INV60)
    Dmin = mul(Distance, C60)
    Diff = sub(Dmin, mul(Chord, C60))
    Summ = add(Dmin, Dmin)
    return Chord, Diff, Summ

def _asin64(x):
    """x87 _CIasin result as left in st0 (64-bit mantissa), as an exact Fraction (NaN outside [-1,1])."""
    if _sp(x) or abs(float(x)) > 1.0: return _NAN if not (_sp(x) and x != x) else x
    return _pc._round64_frac(_pc._asin_td(float(x)))

def _special(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2, fix=True):
    """The three cases fn 0x4785a0 handles BEFORE its general Napier solve (0x4785b1-0x478836).
       Returns (Distance, B1, B2) or None for the general path."""
    if la1 == la2:
        if ns1 == ns2:                                   # SAME LATITUDE, same hemisphere (0x4785d2)
            if ew1 == 4:
                dl = sub(lo1, lo2) if ew2 == 4 else add(lo1, lo2)
            else:
                dl = add(sub(C180, lo1), sub(C180, lo2)) if ew2 == 4 else sub(lo2, lo1)
            colat = sub(C90, la1) if ns1 == 1 else add(la1, C90)
            h = mul(mul(abs(dl), HALF), d2r)
            x = mul(sin80F(mul(colat, d2r)), sin80F(h))
            a64 = _asin64(x)                             # call _CIasin -> st0 (64-bit)
            a53 = a64 if _sp(a64) else r53f(a64)         # fst [esp+0x20]
            dist = mul(a64, r2d); dist = add(dist, dist) # fmul r2d ; fadd st0,st0
            q = divr(cos80F(h), cos80F(a53))             # cos(h) / cos(a) -> fdivp
            bdeg = mul(_asin64(q), r2d)
            if ns1 == 1:
                return dist, bdeg, add(sub(C90, bdeg), 270.0)
            return dist, add(sub(C90, bdeg), C90), add(bdeg, C180)
    elif ns1 == ns2 and add(lo1, lo2) == C180 and (not fix or ew1 != ew2 or {lo1, lo2} == {0.0, C180}):
        # OVER THE POLE (0x4786df). The original tests only lon1+lon2 == 180 and never the E/W flags, so
        # e.g. 100E -> 80E (20 deg apart) came out as 110 deg over the pole. REVIVAL FIX: take this branch only
        # when the two longitudes really are 180 deg apart (opposite flags, or 0 and 180).
        dist = add(sub(C90, la1), sub(C90, la2))
        return (dist, 0.0, 0.0) if ns1 == 1 else (dist, C180, C180)
    if lo1 == lo2 and ew1 == ew2:                        # SAME MERIDIAN (0x478752)
        if ns1 == 1:
            if ns2 == 1:
                d = sub(la1, la2)
                return (d, C180, 0.0) if la1 >= la2 else (d, 0.0, C180)
            return add(la1, la2), C180, 0.0
        if ns2 == 2:
            d = sub(la1, la2)
            return (d, 0.0, C180) if la1 >= la2 else (d, C180, 0.0)
        return add(la1, la2), 0.0, C180
    return None

def _raw(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2, fix=True):
    """fn 0x4785a0: (Distance, Chord, B1, B2, Diff, Sum) exactly as the original computes them
       (fix=True only changes the over-the-pole branch condition)."""

    # colat build (0x47883b..): N -> 90-lat, S -> lat+90
    cl1 = (C90 - la1) if ns1 == 1 else (la1 + C90)
    cl2 = (C90 - la2) if ns2 == 1 else (la2 + C90)
    # dlon build (0x4788e4..)
    if   ew1 == 4 and ew2 == 4: dl = lo1 - lo2
    elif ew1 == 4 and ew2 == 3: dl = lo1 + lo2
    elif ew1 == 3 and ew2 == 4: dl = (C180 - lo1) + (C180 - lo2)
    else:                       dl = lo2 - lo1
    # apex select (0x47885a): ap = 2 if cl1<=cl2 else 1  (per hemisphere combo the disasm hardwires some,
    #   but all reduce to the cl1<=cl2 test)
    if   ns1 == 1 and ns2 == 1: ap = 2 if cl1 <= cl2 else 1
    elif ns1 == 1 and ns2 == 2: ap = 2
    elif ns1 == 2 and ns2 == 1: ap = 1
    else:                       ap = 2 if cl1 <= cl2 else 1

    sp = _special(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2, fix)
    if sp is not None:
        Distance, B1, B2 = sp
        Chord, Diff, Summ = _tail(Distance)
    else:
        hsum = cl1 + cl2
        hd_deg = (cl1 - cl2) if ap == 1 else (cl2 - cl1)
        Distance, Chord, B1, B2, Diff, Summ = _core(hsum, hd_deg, dl, la1, la2, ap)
    return Distance, Chord, B1, B2, Diff, Summ

def _deast(lo1, ew1, lo2, ew2):
    """Signed longitude change from point 1 to point 2, east positive, in (-180, 180]."""
    d = (lo2 if ew2 == 3 else -lo2) - (lo1 if ew1 == 3 else -lo1)
    while d > 180.0: d -= 360.0
    while d <= -180.0: d += 360.0
    return d

def _angdiff(a, b): return abs(((float(a) - float(b) + 180.0) % 360.0) - 180.0)

def bearing1_fixed(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2):
    """REVIVAL FIX. The original's Bearing 1 is right for every eastward trip and exactly reversed (180 deg)
       for every westward one (verified on the live original: its own Second Coordinate, given that bearing,
       travels the opposite way). For a westward trip the bearing is the mirror (360 - x) of the original's
       Bearing 1 for the same trip reflected east<->west, which is eastward and therefore right. A value the
       original already gets right keeps its exact digits."""
    B1 = _raw(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2)[2]
    if not (-180.0 < _deast(lo1, ew1, lo2, ew2) < 0.0) or B1 != B1:
        return B1
    m = _raw(la1, lo1, la2, lo2, ns1, 7 - ew1, ns2, 7 - ew2)[2]
    if m != m:
        return B1
    c = 0.0 if float(m) == 0.0 else sub(C360, m)
    return B1 if _angdiff(B1, c) < 1e-7 else c

def bearing2_fixed(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2, B2):
    """REVIVAL FIX. Bearing 2 is 'the bearing from Coordinate 2 traveling back towards Coordinate 1' (help),
       i.e. Bearing 1 of the trip back. The original's value is kept whenever it already equals that."""
    ref = bearing1_fixed(la2, lo2, la1, lo1, ns2, ew2, ns1, ew1)
    if ref != ref or (B2 == B2 and _angdiff(B2, ref) < 1e-7):
        return B2
    return ref

def great_circle(inp):
    la1 = float(inp.get("lat1") or 0); lo1 = float(inp.get("lon1") or 0)
    la2 = float(inp.get("lat2") or 0); lo2 = float(inp.get("lon2") or 0)
    ns1 = _FL[inp["ns1"]]; ew1 = _FL[inp["ew1"]]; ns2 = _FL[inp["ns2"]]; ew2 = _FL[inp["ew2"]]
    Distance, Chord, B1, B2, Diff, Summ = _raw(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2)
    if Distance == Distance and float(Distance) != 0.0:
        B1 = bearing1_fixed(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2)
        B2 = bearing2_fixed(la1, lo1, la2, lo2, ns1, ew1, ns2, ew2, B2)
    # dialog 0x422aa4: fabs of distance, chord, difference and sum before display;
    # minutes = x*60 and seconds = x*3600 (const 0x498d78), each from the |value| in one multiply
    deg = abs(Distance); ch = abs(Chord)
    return {"dd": _fmtU(deg), "dm": _fmtU(mul(deg, C60)), "ds": _fmtU(mul(deg, 3600.0)),
            "cd": _fmtU(ch), "cm": _fmtU(mul(ch, C60)), "cs": _fmtU(mul(ch, 3600.0)),
            "diff": _fmtU(abs(Diff)),
            "sum": _fmtU(abs(Summ)),
            "b1": _fmtU(B1) + "°", "b2": _fmtU(B2) + "°"}
