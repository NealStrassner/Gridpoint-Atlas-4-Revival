#!/usr/bin/env python3
"""
GPA4 Revival — PORTABLE math engine (pure Python; NO ctypes, NO .exe at runtime).
Reproduces the exact GPA4 dialog outputs bit-for-bit using the reverse-engineered
portable modules (portable_trig, portable_ciacos, portable_pow, portable_msvcrt_trig, portable_fmt, gc_portable).
Handlers: Earth Metrics, Earth->Grid, Grid->Earth, and the Calculator operations.
"""
from fractions import Fraction as _F
import gc_portable as _g
from portable_fmt import fmtU

D2R = 0.017453292519943295
PI  = 3.141592653589793
R2D = 57.29577951308232

def _r53(x): return _g.r53f(x if isinstance(x, _F) else _F(x))

def degfmt(x):
    """Earth Metrics displacement fields (3104/3105/3106). GPA4's print routine fn 0x4847a0 formats
    with "%.16lf" (MFC sprintf -> msvcrt _cftof) and keeps the left 17 characters (18 for "0."),
    which is exactly fmtU (e.g. lat 45.4 -> -0.79999999999999)."""
    if x == 0: return "0." + "0" * 16
    return fmtU(x)

# ---------------------------------------------------------------- Earth Metrics (U6)
def _em_radius(lat):                 # x87 register chain: cos64(lat*d2r) then *21600 /pi *0.5 (each op 53-bit)
    c = _g.cos80F(_F(lat * D2R))     # fcos -> 64-bit mantissa
    r = _r53(c * _F(21600.0))        # fmul 21600 -> 53
    r = _r53(_F(r) / _F(PI))         # fdiv pi   -> 53
    return _r53(_F(r) * _F(0.5))     # fmul 0.5  -> 53

def earth_metrics(inp):
    lat = float(inp.get("lat", 0) or 0)
    if lat == 90.0:                  # pole guard (helper 0x483a90): small circle at the pole is a point
        r = c = a = v = 0.0
    else:
        r = _em_radius(lat)
        c = _r53(_F(_r53(_F(r) * _F(PI))) * _F(2.0))     # circumference: (r*pi) then *2, in-register
        a = _r53(_F(_r53(_F(r) * _F(r))) * _F(PI))       # area: (r*r) then *pi
        v = r * r; v = v * r; v = v * PI; v = v * (4.0 / 3.0)   # volume from stored radius (float64 = PC53)
    isEq = abs(lat) < 1e-12
    full = "Great" if isEq else "Small"; ab = "GCR" if isEq else "SCR"
    return {
        "dp": degfmt(90.0 - lat) + "°",
        "de": degfmt(lat) + "°",
        "dd": degfmt((90.0 - lat) - lat) + "°",
        "r": fmtU(r) + " minutes of arc",
        "c": fmtU(c) + " minutes of arc",
        "a": fmtU(a) + " square minutes of arc",
        "v": fmtU(v) + " cubic minutes of arc",
        "rlbl": full + " Circle Radius (" + ab + ")",
        "clbl": full + " Circle Circumference",
        "albl": full + " Circle Area",
        "vlbl": "Volume of Sphere with the " + ab,
    }

# ---------------------------------------------------------------- Grid conversions (U9 Earth->Grid, U10 Grid->Earth)
import portable_ciacos as _pc
_PI2 = 1.5707963267948966; _TWOPI = 6.283185307179586; _RR = 1.0
# forward pole base-block (sin/cos of pole seeds, obj+0x1428); reverse block (obj+0x1458) differs in the last ULP
_FS0, _FC0, _FS1, _FC1 = 0.9658130027653076, 0.2592397417246439, -0.2002456712122129, 0.9797457176026698
_RE0, _RE1, _RE2, _RE3 = 0.9658130027653075, -0.259239741724644, -0.2002456712122129, 0.9797457176026698

def _tail(colat, lon_rad, signC):        # Bruce's degree-conversion tail (shared forward/reverse)
    lon_s = (_TWOPI - lon_rad) if signC < 0 else lon_rad
    ca = abs(colat); ls = abs(lon_s)
    lat_rad = (ca - _PI2) if ca > _PI2 else (_PI2 - ca)
    lon_fin = (_TWOPI - ls) if ls > PI else ls
    gns = "N" if colat <= _PI2 else "S"; gew = "W" if signC >= 0 else "E"
    return fmtU(lat_rad * R2D) + "° " + gns + " Lat     " + fmtU(lon_fin * R2D) + "° " + gew + " Long"

_3PI2 = 4.71238898038469                # obj+0x13d0

def _inverse(x, z, y):
    """His 0x42f790 in full: colat = acos(z/R); POLE GUARDS when the x / y components are within 1e-10 of 0
    (longitude set directly to 0, pi/2, pi or 3pi/2 instead of the acos, which fails there); then the
    degree / N-S / E-W tail (0x42f973..0x42fa43). Shared by Earth->Grid (x=O0,z=O2,y=T1) and
    Grid->Earth (x=outA,z=outB,y=outC)."""
    nan = lambda v: v != v
    A = _pc.acos(_r53(_F(z) / _F(_RR)))
    bx = (x == 0.0) or abs(x) <= 1e-10
    by = (y == 0.0) or abs(y) <= 1e-10
    B = None                             # [esp+0x18]: written only by the general (acos) path
    if bx:
        if by:
            L = 0.0
            if z == 1.0: A = 0.0
            elif z == -1.0: A = PI
        else:
            L = _3PI2 if y < 0 else _PI2
    elif by:
        L = PI if x < 0 else 0.0
    else:
        s2 = _g.sin80(A); B = _pc.acos(_r53(_F(x) / _F(_r53(s2 * _F(_RR)))))
        L = (_TWOPI - B) if (nan(y) or y < 0) else B
    A = abs(A); L = abs(L)
    nan = lambda v: v != v             # x87 fcom: unordered (NaN) sets C0 and C3, so NaN tests as 'less' / 'less-or-equal'
    gns = "N" if (nan(A) or A <= _PI2) else "S"
    lat_rad = (_PI2 - A) if (nan(A) or A <= _PI2) else (A - _PI2)
    s = (_TWOPI - L) if (nan(L) or L <= PI) else B
    gew = "E" if (s is None or nan(s) or s < PI or s == _TWOPI) else "W"   # s None = his unwritten [esp+0x18] (only at grid lon 90 with x~0, y<0): the live original shows E
    if L > PI: L = _TWOPI - L
    return fmtU(lat_rad * R2D) + "° " + gns + " Lat     " + fmtU(L * R2D) + "° " + gew + " Long"

def _wlon(lon, ew):                     # his 0x42fe70: West folds to (180-lon)+180, EXCEPT exactly 0 -> 0 and exactly 180 -> 180
    if ew == "E" or lon == 0.0 or lon == 180.0: return 0.0 if (ew != "E" and lon == 0.0) else lon
    return (180.0 - lon) + 180.0

def earth_to_grid(inp):
    lat = float(inp.get("lat") or 0); lon = float(inp.get("lon") or 0)
    ns = inp.get("ns", "N"); ew = inp.get("ew", "E")
    lateff = lat if ns == "N" else -lat
    loneff = _wlon(lon, ew)
    cr = _r53(_F(_r53(_F(90.0) - _F(lateff))) * _F(D2R)); lr = _r53(_F(loneff) * _F(D2R))
    sc = _g.sin80(cr); cc = _g.cos80(cr); sl = _g.sin80(lr); cl = _g.cos80(lr)
    x = _r53(_F(_r53(sc * cl)) * _F(_RR)); y = _r53(cc * _F(_RR)); z = _r53(_F(_r53(sc * sl)) * _F(_RR))
    T0 = _r53(_F(-_r53(_F(x) * _F(_FC0))) - _F(_r53(_F(z) * _F(_FS0))))
    T1 = _r53(_F(-_r53(_F(x) * _F(_FS0))) + _F(_r53(_F(z) * _F(_FC0))))
    O0 = _r53(_F(_r53(_F(y) * _F(_FS1))) + _F(_r53(_F(T0) * _F(_FC1))))
    O2 = _r53(_F(-_r53(_F(T0) * _F(_FS1))) + _F(_r53(_F(y) * _F(_FC1))))
    return {"grid": _inverse(O0, O2, T1)}

def grid_to_earth(inp):
    glat = float(inp.get("lat") or 0); glon = float(inp.get("lon") or 0)
    ns = inp.get("ns", "N"); ew = inp.get("ew", "E")
    lateff = glat if ns == "N" else -glat
    loneff = _wlon(glon, ew)
    cr = _r53(_F(_r53(_F(90.0) - _F(lateff))) * _F(D2R)); lr = _r53(_F(loneff) * _F(D2R))
    sc = _g.sin80(cr); cc = _g.cos80(cr); sl = _g.sin80(lr); cl = _g.cos80(lr)
    x = _r53(_F(_r53(sc * cl)) * _F(_RR)); y = _r53(cc * _F(_RR)); z = _r53(_F(_r53(sc * sl)) * _F(_RR))
    Cval = _r53(_F(_r53(_F(x) * _F(_RE3))) - _F(_r53(_F(y) * _F(_RE2))))
    outB = _r53(_F(_r53(_F(x) * _F(_RE2))) + _F(_r53(_F(y) * _F(_RE3))))
    outA = _r53(_F(_r53(_F(Cval) * _F(_RE1))) + _F(_r53(_F(z) * _F(_RE0))))
    outC = _r53(_F(_r53(_F(Cval) * _F(_RE0))) - _F(_r53(_F(z) * _F(_RE1))))
    return {"earth": _inverse(outA, outB, outC)}

# ---------------------------------------------------------------- Calculator (U1) — fully portable
def calc_op(inp):
    import portable_pow as _pp, portable_msvcrt_trig as _pt
    op = inp.get("op"); a = float(inp.get("a") or 0); b = float(inp.get("b") or 0)
    if   op == "pow":   v = _pp.pow(a, b)
    elif op == "cubrt": v = _pp.pow(a, 1.0 / 3.0)
    elif op == "sin":   v = _pt.sin(a * D2R)
    elif op == "cos":   v = _pt.cos(a * D2R)
    elif op == "tan":   v = _pt.tan(a * D2R)
    else: return {"error": "unknown op"}
    return {"v": v}
