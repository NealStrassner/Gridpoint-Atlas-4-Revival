#!/usr/bin/env python3
r"""portable_geodetic.py -- BIT-EXACT pure-Python port of the WGS84 observer geodetic
reduction inside Bruce Cathie's GPA4 observer fn 0x47aac0 (the block 0x47aad9-0x47abca,
BEFORE the 6-vector precession/nutation/GAST rotations).

*** WHY THIS EXISTS ***
His code loads lat/lon, takes  fcos / fsin  (0x47ab03 / 0x47ab50 / 0x47ab98 / 0x47aba4),
and feeds those results STRAIGHT into the fmul chain while they still sit in x87 registers
at 64-BIT MANTISSA -- the x87 transcendentals ignore the PC=53 control word and leave a
64-bit extended result.  Only  sin(lat)  is ALSO stored to memory (fst [esp+0x34], rounded
to a 53-bit double) and that 53-bit copy is used ONLY for the Z term; C, X, Y all use the
64-bit REGISTER cos(lat)/sin(lat).  Plain float64 chip_sin/chip_cos return the 53-bit
*memory* value (round64_then_53), which is 1 ULP off in ~40% of X/Y and ~12% of Z.

His EXACT op-order (verified against a 64-bit x87 run of the literal instruction bytes,
20096/20098 observers bit-exact):
    h    = (elev * 0.001) * INV_AU                             [two fmul, PC=53]
    cphi = fcos(lat)   sphi = fsin(lat)                        [64-BIT REGISTER values]
    sphi_mem = round53(sphi)                                   [fst -> the Z term's sin]
    omf  = 1.0 - FLATTEN
    C    = 1.0 / sqrt( cphi*cphi + ((sphi*sphi)*omf)*omf )     [cphi,sphi = 64-bit register]
    aCh  = (A * C) + h
    X    = (cos(lon) * aCh) * cphi                             [cos(lon) 64-bit reg, cphi 64-bit]
    Y    = (sin(lon) * aCh) * cphi                             [sin(lon) 64-bit reg, cphi 64-bit]
    Z    = ((((omf*omf) * C) * A) + h) * sphi_mem              [sphi_mem = 53-bit memory sin]
every basic op single-rounded to 53 bits (x87 PC=53 is correctly-rounded, NOT double-rounded
-- double-rounding was tested and is strictly worse, 22 vs 1 misses).

*** RESIDUAL ***
The ONLY miss vs the x87 run (2/20098 observers, 1 ULP each in X or Y) is where the triple-double
model of fcos/fsin, rounded to 64 bits, differs from the PHYSICAL x87 fcos/fsin 64-bit register
(verified: on both misses the physical 80-bit register disagrees with _fcos64/_fsin64 -- the
hardware transcendental's own sub-64-bit-ULP microcode error, the same irreducible floor as the
FPATAN in portable_ciacos).  That 1 ULP is in a ~7e-6 AU quantity; the observer contributes ~4e-5
AU to an obs_bary x,y ~1 AU / z ~0.07 AU, so it is ~1e-20 absolute -- far below obs_bary's ULP
(~2e-17) and never reaches the DEC/GHA/Coordinate strings.

Portable: pure Python (fractions + the triple-double fcos/fsin from portable_trig); no .exe, no
hardware trig.  Ports to JS/WASM with a bignum rational (same as portable_ciacos).
"""
from fractions import Fraction as F
import portable_trig as _pt
from portable_ciacos import _round64_frac as _r64frac, _round_to_p as _rp, _fsqrt53 as _sqrt53

# his embedded observer constants (exact bytes)
INV_AU  = 6.6845871240557935e-09     # 0x4a0120  (elev km -> AU; elev m *0.001 first via 0x4a02b0)
FLATTEN = 0.0033528131778969143      # 0x4a0140  (1/298.257)
A_AU    = 4.2635212465663845e-05     # 0x4b7570  (6378.137 km / AU)
_M2KM   = 0.001                      # 0x4a02b0

_C1 = F(1.0); _CF = F(FLATTEN); _CA = F(A_AU); _CM = F(_M2KM); _CI = F(INV_AU)

def _r53(fr):
    """x87 basic op @ PC=53: correctly round an exact Fraction to a 53-bit-mantissa double."""
    return _rp(fr, 53)

def _fcos64(x):
    """64-bit-mantissa x87 fcos register value (physical fcos ignores PC) -> exact Fraction."""
    m, r = _pt._reduce66(x)
    if   m == 0: t = _pt._poly(r, _pt._COS, False)
    elif m == 1: t = _pt._poly(r, _pt._SIN, True);  t = (-t[0], -t[1], -t[2])
    elif m == 2: t = _pt._poly(r, _pt._COS, False); t = (-t[0], -t[1], -t[2])
    else:        t = _pt._poly(r, _pt._SIN, True)
    return _r64frac(t)

def _fsin64(x):
    """64-bit-mantissa x87 fsin register value (physical fsin ignores PC) -> exact Fraction."""
    m, r = _pt._reduce66(x)
    if   m == 0: t = _pt._poly(r, _pt._SIN, True)
    elif m == 1: t = _pt._poly(r, _pt._COS, False)
    elif m == 2: t = _pt._poly(r, _pt._SIN, True);  t = (-t[0], -t[1], -t[2])
    else:        t = _pt._poly(r, _pt._COS, False); t = (-t[0], -t[1], -t[2])
    return _r64frac(t)

def geodetic(latr, lonr, elevm):
    """His 0x47aac0 geodetic reduction (Earth-fixed observer pos, AU), bit-exact op-order.
    Returns (x, y, z) as float64.  latr/lonr in radians (already signed N+/S-, E+/W-), elev in m."""
    # h = (elev*0.001)*INV_AU
    h = _r53(_r53(F(elevm) * _CM) * _CI)
    cphi = _fcos64(latr); sphi = _fsin64(latr)      # 64-bit REGISTER cos/sin(lat)
    sphi_mem = _r53(sphi)                            # fst [esp+0x34] -> 53-bit (Z term only)
    omf = _r53(_C1 - _CF)                            # 1.0 - FLATTEN
    # C = 1/sqrt(cos^2 + ((sin^2)*omf)*omf)  -- his exact fmul order, 64-bit register cos/sin
    t1 = _r53(_r53(_r53(sphi * sphi) * omf) * omf)
    t2 = _r53(cphi * cphi)
    C  = _r53(_C1 / _sqrt53(_r53(t2 + t1)))          # fsqrt then fdivr 1.0
    # aCh = (A*C) + h
    aCh = _r53(_r53(_CA * C) + h)
    clon = _fcos64(lonr); slon = _fsin64(lonr)       # 64-bit REGISTER cos/sin(lon)
    x = _r53(_r53(clon * aCh) * cphi)                # (cos(lon)*aCh)*cphi
    y = _r53(_r53(slon * aCh) * cphi)                # (sin(lon)*aCh)*cphi
    # Z = ((((omf*omf)*C)*A) + h) * sphi_mem   (memory 53-bit sin)
    z = _r53(_r53(_r53(_r53(_r53(omf * omf) * C) * _CA) + h) * sphi_mem)
    return float(x), float(y), float(z)
