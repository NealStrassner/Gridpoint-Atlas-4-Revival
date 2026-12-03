#!/usr/bin/env python3
# Great Circle DISTANCE (U2), generic N/E branch — FULLY PORTABLE, bit-exact vs real GPA4 (18/18 = 6 cases x 3 fields).
# No chip, no .exe, no mpmath. Uses portable_trig + Fraction to model the x87 REGISTER CHAIN exactly:
#   KEY: x87 transcendentals (fsin/fcos/fptan/fpatan) leave a 64-bit-mantissa result and IGNORE PC=53;
#        only the following basic op (+ - * /) rounds to 53-bit at PC=53. So keep trig at 64-bit, round
#        each arithmetic step to 53-bit. (Flat float64 loses this on the sin-branch of p2 + final sin(t1)/sin(t2).)
import os
from fractions import Fraction
import portable_trig as pt
from portable_fmt import fmtU as _fmtU

d2r = 0.017453292519943295; r2d = 57.29577951308232
def r17t16(v):                       # GPA4's truncating readout, now PURE (via portable_fmt = bit-exact msvcrt)
    return _fmtU(v)

def round_to_p(F, p):                    # round exact Fraction F to p-bit mantissa (round-half-even)
    if F == 0: return Fraction(0)
    sign = 1 if F > 0 else -1; A = abs(F)
    l = A.numerator.bit_length() - A.denominator.bit_length()
    if (Fraction(2)**l) > A: l -= 1
    while (Fraction(2)**(l+1)) <= A: l += 1
    k = l - (p-1); scaled = A / (Fraction(2)**k)
    fl = scaled.numerator // scaled.denominator; frac = scaled - fl
    if frac > Fraction(1, 2): fl += 1
    elif frac == Fraction(1, 2) and fl % 2 == 1: fl += 1
    if fl >= (1 << p): fl >>= 1; k += 1
    return sign * Fraction(fl) * (Fraction(2)**k)
def r53f(F): return float(round_to_p(F, 53))
def td2F(t): return Fraction(t[0]) + Fraction(t[1]) + Fraction(t[2])

def _fr_to_td(F):
    hi = float(round_to_p(F, 53)); F2 = F - Fraction(hi)
    mid = float(round_to_p(F2, 53)); F3 = F2 - Fraction(mid)
    lo = float(round_to_p(F3, 53)); return (hi, mid, lo)
def _reduce66_F(F):
    x = float(round_to_p(F, 64)); kk = round(x * pt.TWO_OVER_PI); fk = float(kk)
    kp = pt.td_mul((fk, 0.0, 0.0), pt.PIO2_66)
    return kk & 3, pt.td_add(_fr_to_td(F), (-kp[0], -kp[1], -kp[2]))
def sin80F(F):                            # x87 fsin -> 64-bit-mantissa Fraction
    m, r = _reduce66_F(F)
    if m == 0: t = pt._poly(r, pt._SIN, True)
    elif m == 1: t = pt._poly(r, pt._COS, False)
    elif m == 2: t = pt._poly(r, pt._SIN, True); t = (-t[0], -t[1], -t[2])
    else: t = pt._poly(r, pt._COS, False); t = (-t[0], -t[1], -t[2])
    return round_to_p(td2F(t), 64)
def cos80F(F):
    m, r = _reduce66_F(F)
    if m == 0: t = pt._poly(r, pt._COS, False)
    elif m == 1: t = pt._poly(r, pt._SIN, True); t = (-t[0], -t[1], -t[2])
    elif m == 2: t = pt._poly(r, pt._COS, False); t = (-t[0], -t[1], -t[2])
    else: t = pt._poly(r, pt._SIN, True)
    return round_to_p(td2F(t), 64)
def tan80F(F):
    m, r = _reduce66_F(F)
    s = td2F(pt._poly(r, pt._SIN, True)); c = td2F(pt._poly(r, pt._COS, False))
    return round_to_p((-c/s) if (m & 1) else (s/c), 64)
def atan80F(F): return round_to_p(td2F(pt._td_atan(float(round_to_p(F, 64)))), 64)
def sin80(x): return sin80F(Fraction(x))
def cos80(x): return cos80F(Fraction(x))
def tan80(x): return tan80F(Fraction(x))
def atan80(F): return atan80F(F if isinstance(F, Fraction) else Fraction(F))

def gc_distance(lat1, lon1, lat2, lon2):  # generic both-North / both-East branch -> distance in degrees
    colat1 = 90.0 - lat1; colat2 = 90.0 - lat2; dLon = lon1 - lon2
    dch = r53f(Fraction(r53f(Fraction(r53f(Fraction(colat1) - Fraction(colat2))) * Fraction(0.5))) * Fraction(d2r))
    mc  = r53f(Fraction(r53f(Fraction(r53f(Fraction(colat2) + Fraction(colat1))) * Fraction(0.5))) * Fraction(d2r))
    hl  = r53f(Fraction(r53f(Fraction(dLon) * Fraction(0.5))) * Fraction(d2r))
    cot = r53f(Fraction(1) / tan80(hl))
    inv_cos = Fraction(r53f(Fraction(1) / cos80(mc)))
    p1 = Fraction(r53f(inv_cos * cos80(dch))); p1 = Fraction(r53f(p1 * Fraction(cot))); t1 = atan80(p1)
    inv_sin = Fraction(r53f(Fraction(1) / sin80(mc)))
    p2 = Fraction(r53f(inv_sin * sin80(dch))); p2 = Fraction(r53f(p2 * Fraction(cot))); t2 = atan80(p2)
    inv_sin_t2 = Fraction(r53f(Fraction(1) / sin80F(t2)))
    p3 = Fraction(r53f(inv_sin_t2 * sin80F(t1))); p3 = Fraction(r53f(p3 * tan80(dch))); D = atan80(p3)
    return r53f(Fraction(r53f(D + D)) * Fraction(r2d))
