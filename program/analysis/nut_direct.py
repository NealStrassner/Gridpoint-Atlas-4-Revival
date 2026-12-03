#!/usr/bin/env python3
r"""
nut_direct.py -- direct pure-Python transcription of Bruce Cathie's GPA4 nutation routine
0x47b570 (with its fundamental-argument callee 0x480b90), bit-identical to his code.
Every constant below is the exact double from his image (hex literal = the stored bit pattern).

Arithmetic model: his x87 runs with precision control = 53 bits, so every
FPU operation rounds to float64 == one Python float operation.  The only transcendentals are
fsin/fcos, modelled by portable_trig.chip_sin/chip_cos (the x87's 66-bit-pi argument reduction,
result rounded 64 -> 53).  His mod helper 0x47af30 is a - floor(a/m)*m.  Each statement below is
one instruction (or one helper call) of his code, in his order.

What his routine computes (and why it is NOT the textbook derivative):
  * fundamental arguments l, l', F, D, Om (arcsec polynomials -> rad, mod 2pi) and their
    "rates" (arcsec/century -> rad/day, ALSO reduced mod 2pi, so a negative rate becomes
    rate + 2pi).  His Om rate adds +6962890.539 where the IAU value is -6962890.539.
  * a 106-row IAU-1980 series, summed in table order.  Per row the argument-rate is the same
    multiplier combination of the rates, again reduced mod 2pi.
  * dpsi_rate += (Bpsi*sin)/36525 + (cos*(Apsi+Bpsi*T))*argrate
    deps_rate -= (Beps*cos)/36525 + ((Aeps+Beps*T)*sin)*argrate
  * final scaling: x = (ARCSEC2RAD*x)*1e-4 for all four outputs.

nut_rates(jd) -> (dpsi, deps, dpsi_rate, deps_rate)  in radians (rates per his units).
"""
import math
from portable_trig import chip_sin as _fsin, chip_cos as _fcos   # x87-faithful fsin/fcos

_h = float.fromhex

# ---- his constants (address in his image : value) ----
J2000      = _h('0x1.2b42c80000000p+21')   # 0x4a0148  2451545.0
DAYS_CENT  = _h('0x1.1d5a000000000p+15')   # 0x4a0150  36525.0
E4         = _h('0x1.a36e2eb1c432dp-14')   # 0x4a0308  0.0001
ARCSEC2RAD = _h('0x1.455a5b2ff8f9dp-18')   # 0x4b7588  4.84813681109536e-06
TWO_PI     = _h('0x1.921fb54442d18p+2')    # 0x4b75b8  6.283185307179586
PER_DAY    = _h('0x1.cb55cbc173dd3p-16')   # 0x4a03f0  2.7378507871321012e-05 (1/36525)

# l  (Moon mean anomaly)
L_0   = _h('0x1.da7aaee978d50p+18')        # 0x4a0408  485866.733
L_1   = _h('0x1.9995444a88312p+30')        # 0x4a0410  1717915922.633
L_2   = _h('0x1.f4f5c28f5c28fp+4')         # 0x4a0418  31.31
L_3   = _h('0x1.0624dd2f1a9fcp-4')         # 0x4a0420  0.064
L_2R  = _h('0x1.f4f5c28f5c28fp+5')         # 0x4a0400  62.62   (2*31.31)
L_3R  = _h('0x1.89374bc6a7efap-3')         # 0x4a03f8  0.192   (3*0.064)
# l' (Sun mean anomaly)
LP_0  = _h('0x1.3a3bbcdd2f1aap+20')        # 0x4a03e0  1287099.804
LP_1  = _h('0x1.ee5f294e56042p+26')        # 0x4a03e8  129596581.224
LP_2  = _h('0x1.276c8b4395810p-1')         # 0x4a03d8  0.577
LP_3  = _h('0x1.89374bc6a7efap-7')         # 0x4a03d0  0.012
LP_2R = _h('0x1.276c8b4395810p+0')         # 0x4a03c8  1.154
LP_3R = _h('0x1.26e978d4fdf3cp-5')         # 0x4a03c0  0.036000000000000004
# F  (Moon argument of latitude)
F_0   = _h('0x1.47e8b820c49bap+18')        # 0x4a03b0  335778.877
F_1   = _h('0x1.9ebc517c8c49cp+30')        # 0x4a03b8  1739527263.137
F_2   = _h('0x1.a8395810624ddp+3')         # 0x4a03a8  13.257
F_3   = _h('0x1.6872b020c49bap-7')         # 0x4a03a0  0.011
F_2R  = _h('0x1.a8395810624ddp+4')         # 0x4a0398  26.514
F_3R  = _h('0x1.0e5604189374cp-5')         # 0x4a0390  0.033
# D  (Moon mean elongation)
D_0   = _h('0x1.05c854e978d50p+20')        # 0x4a0378  1072261.307
D_1   = _h('0x1.7e2d03054fdf4p+30')        # 0x4a0380  1602961601.328
D_2   = _h('0x1.b90624dd2f1aap+2')         # 0x4a0370  6.891
D_3   = _h('0x1.374bc6a7ef9dbp-6')         # 0x4a0388  0.019
D_2R  = _h('0x1.b90624dd2f1aap+3')         # 0x4a0360  13.782
D_3R  = _h('0x1.d2f1a9fbe76c8p-5')         # 0x4a0368  0.056999999999999995
# Om (longitude of the Moon's ascending node)
OM_0  = _h('0x1.b79c11eb851ecp+18')        # 0x4a0350  450160.28
OM_1  = _h('0x1.a8fb2a27ef9dbp+22')        # 0x4a0358  6962890.539
OM_2  = _h('0x1.dd1eb851eb852p+2')         # 0x4a0340  7.455
OM_3  = _h('0x1.0624dd2f1a9fcp-7')         # 0x4a0348  0.008
OM_2R = _h('0x1.dd1eb851eb852p+3')         # 0x4a0338  14.91
OM_3R = _h('0x1.89374bc6a7efap-6')         # 0x4a0330  0.024
# (0x480b90 also computes a sixth argument from 0x4a0310..0x4a0328; 0x47b570 never reads it.)

# ---- his 106-row series table (built on the stack at 0x47b585..0x4807a2) ----
# row = (Apsi, Bpsi, Aeps, Beps, m_l, m_l', m_F, m_D, m_Om); every literal is the exact double.
NUT_TABLE = (
    (-171996.0, -174.2, 92025.0, 8.9, 0.0, 0.0, 0.0, 0.0, 1.0),
    (2062.0, 0.2, -895.0, 0.5, 0.0, 0.0, 0.0, 0.0, 2.0),
    (46.0, 0.0, -24.0, 0.0, -2.0, 0.0, 2.0, 0.0, 1.0),
    (11.0, 0.0, 0.0, 0.0, 2.0, 0.0, -2.0, 0.0, 0.0),
    (-3.0, 0.0, 1.0, 0.0, -2.0, 0.0, 2.0, 0.0, 2.0),
    (-3.0, 0.0, 0.0, 0.0, 1.0, -1.0, 0.0, -1.0, 0.0),
    (-2.0, 0.0, 1.0, 0.0, 0.0, -2.0, 2.0, -2.0, 1.0),
    (1.0, 0.0, 0.0, 0.0, 2.0, 0.0, -2.0, 0.0, 1.0),
    (-13187.0, -1.6, 5736.0, -3.1, 0.0, 0.0, 2.0, -2.0, 2.0),
    (1426.0, -3.4, 54.0, -0.1, 0.0, 1.0, 0.0, 0.0, 0.0),
    (-517.0, 1.2, 224.0, -0.6, 0.0, 1.0, 2.0, -2.0, 2.0),
    (217.0, -0.5, -95.0, 0.3, 0.0, -1.0, 2.0, -2.0, 2.0),
    (129.0, 0.1, -70.0, 0.0, 0.0, 0.0, 2.0, -2.0, 1.0),
    (48.0, 0.0, 1.0, 0.0, 2.0, 0.0, 0.0, -2.0, 0.0),
    (-22.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, -2.0, 0.0),
    (17.0, -0.1, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0),
    (-15.0, 0.0, 9.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0),
    (-16.0, 0.1, 7.0, 0.0, 0.0, 2.0, 2.0, -2.0, 2.0),
    (-12.0, 0.0, 6.0, 0.0, 0.0, -1.0, 0.0, 0.0, 1.0),
    (-6.0, 0.0, 3.0, 0.0, -2.0, 0.0, 0.0, 2.0, 1.0),
    (-5.0, 0.0, 3.0, 0.0, 0.0, -1.0, 2.0, -2.0, 1.0),
    (4.0, 0.0, -2.0, 0.0, 2.0, 0.0, 0.0, -2.0, 1.0),
    (4.0, 0.0, -2.0, 0.0, 0.0, 1.0, 2.0, -2.0, 1.0),
    (-4.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -1.0, 0.0),
    (1.0, 0.0, 0.0, 0.0, 2.0, 1.0, 0.0, -2.0, 0.0),
    (1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -2.0, 2.0, 1.0),
    (-1.0, 0.0, 0.0, 0.0, 0.0, 1.0, -2.0, 2.0, 0.0),
    (1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0),
    (1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 1.0, 1.0),
    (-1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, -2.0, 0.0),
    (-2274.0, -0.2, 977.0, -0.5, 0.0, 0.0, 2.0, 0.0, 2.0),
    (712.0, 0.1, -7.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0),
    (-386.0, -0.4, 200.0, 0.0, 0.0, 0.0, 2.0, 0.0, 1.0),
    (-301.0, 0.0, 129.0, -0.1, 1.0, 0.0, 2.0, 0.0, 2.0),
    (-158.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, -2.0, 0.0),
    (123.0, 0.0, -53.0, 0.0, -1.0, 0.0, 2.0, 0.0, 2.0),
    (63.0, 0.0, -2.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0),
    (63.0, 0.1, -33.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0),
    (-58.0, -0.1, 32.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0),
    (-59.0, 0.0, 26.0, 0.0, -1.0, 0.0, 2.0, 2.0, 2.0),
    (-51.0, 0.0, 27.0, 0.0, 1.0, 0.0, 2.0, 0.0, 1.0),
    (-38.0, 0.0, 16.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0),
    (29.0, 0.0, -1.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0),
    (29.0, 0.0, -12.0, 0.0, 1.0, 0.0, 2.0, -2.0, 2.0),
    (-31.0, 0.0, 13.0, 0.0, 2.0, 0.0, 2.0, 0.0, 2.0),
    (26.0, 0.0, -1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0),
    (21.0, 0.0, -10.0, 0.0, -1.0, 0.0, 2.0, 0.0, 1.0),
    (16.0, 0.0, -8.0, 0.0, -1.0, 0.0, 0.0, 2.0, 1.0),
    (-13.0, 0.0, 7.0, 0.0, 1.0, 0.0, 0.0, -2.0, 1.0),
    (-10.0, 0.0, 5.0, 0.0, -1.0, 0.0, 2.0, 2.0, 1.0),
    (-7.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, -2.0, 0.0),
    (7.0, 0.0, -3.0, 0.0, 0.0, 1.0, 2.0, 0.0, 2.0),
    (-7.0, 0.0, 3.0, 0.0, 0.0, -1.0, 2.0, 0.0, 2.0),
    (-8.0, 0.0, 3.0, 0.0, 1.0, 0.0, 2.0, 2.0, 2.0),
    (6.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.0),
    (6.0, 0.0, -3.0, 0.0, 2.0, 0.0, 2.0, -2.0, 2.0),
    (-6.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0, 2.0, 1.0),
    (-7.0, 0.0, 3.0, 0.0, 0.0, 0.0, 2.0, 2.0, 1.0),
    (6.0, 0.0, -3.0, 0.0, 1.0, 0.0, 2.0, -2.0, 1.0),
    (-5.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0, -2.0, 1.0),
    (5.0, 0.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, 0.0),
    (-5.0, 0.0, 3.0, 0.0, 2.0, 0.0, 2.0, 0.0, 1.0),
    (-4.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -2.0, 0.0),
    (4.0, 0.0, 0.0, 0.0, 1.0, 0.0, -2.0, 0.0, 0.0),
    (-4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0),
    (-3.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0),
    (3.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.0, 0.0),
    (-3.0, 0.0, 1.0, 0.0, 1.0, -1.0, 2.0, 0.0, 2.0),
    (-3.0, 0.0, 1.0, 0.0, -1.0, -1.0, 2.0, 2.0, 2.0),
    (-2.0, 0.0, 1.0, 0.0, -2.0, 0.0, 0.0, 0.0, 1.0),
    (-3.0, 0.0, 1.0, 0.0, 3.0, 0.0, 2.0, 0.0, 2.0),
    (-3.0, 0.0, 1.0, 0.0, 0.0, -1.0, 2.0, 2.0, 2.0),
    (2.0, 0.0, -1.0, 0.0, 1.0, 1.0, 2.0, 0.0, 2.0),
    (-2.0, 0.0, 1.0, 0.0, -1.0, 0.0, 2.0, -2.0, 1.0),
    (2.0, 0.0, -1.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0),
    (-2.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0),
    (2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0),
    (2.0, 0.0, -1.0, 0.0, 0.0, 0.0, 2.0, 1.0, 2.0),
    (1.0, 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 2.0),
    (-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -4.0, 0.0),
    (1.0, 0.0, -1.0, 0.0, -2.0, 0.0, 2.0, 2.0, 2.0),
    (-2.0, 0.0, 1.0, 0.0, -1.0, 0.0, 2.0, 4.0, 2.0),
    (-1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, -4.0, 0.0),
    (1.0, 0.0, -1.0, 0.0, 1.0, 1.0, 2.0, -2.0, 2.0),
    (-1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 2.0, 2.0, 1.0),
    (-1.0, 0.0, 1.0, 0.0, -2.0, 0.0, 2.0, 4.0, 2.0),
    (1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 4.0, 0.0, 2.0),
    (1.0, 0.0, 0.0, 0.0, 1.0, -1.0, 0.0, -2.0, 0.0),
    (1.0, 0.0, -1.0, 0.0, 2.0, 0.0, 2.0, -2.0, 1.0),
    (-1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 2.0, 2.0, 2.0),
    (-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 1.0),
    (1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, -2.0, 2.0),
    (1.0, 0.0, 0.0, 0.0, 3.0, 0.0, 2.0, -2.0, 2.0),
    (-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, -2.0, 0.0),
    (1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 1.0),
    (1.0, 0.0, 0.0, 0.0, -1.0, -1.0, 0.0, 2.0, 1.0),
    (-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -2.0, 0.0, 1.0),
    (-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, -1.0, 2.0),
    (-1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.0),
    (-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, -2.0, -2.0, 0.0),
    (-1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 2.0, 0.0, 1.0),
    (-1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, -2.0, 1.0),
    (-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, -2.0, 2.0, 0.0),
    (1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 2.0, 0.0),
    (-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 4.0, 2.0),
    (1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0),
)


def _mod(a, m):
    """his 0x47af30: a - floor(a/m)*m."""
    return a - math.floor(a / m) * m


def fund_args(T):
    """his 0x480b90: ((l, l', F, D, Om), (rates)) in rad and rad/day, each reduced mod 2pi.
    Operand order is his instruction order (0x480bbd..0x480ea0)."""
    T2 = T * T
    T3 = T2 * T
    # l  (0x480bd1..0x480bfe)
    l = _mod((((T3 * L_3 + T2 * L_2) + T * L_1) + L_0) * ARCSEC2RAD, TWO_PI)
    # l rate (0x480c07..0x480c44)
    l_r = _mod((((T * L_2R + T2 * L_3R) + L_1) * ARCSEC2RAD) * PER_DAY, TWO_PI)
    # l' (0x480c4d..0x480c91)
    lp = _mod(((((T * LP_1 + LP_0) - T2 * LP_2) - T3 * LP_3)) * ARCSEC2RAD, TWO_PI)
    # l' rate (0x480c9a..0x480cd7)
    lp_r = _mod((((LP_1 - T * LP_2R) - T2 * LP_3R) * ARCSEC2RAD) * PER_DAY, TWO_PI)
    # F  (0x480ce0..0x480d23)
    F = _mod(((((T * F_1 + F_0) - T2 * F_2) + T3 * F_3)) * ARCSEC2RAD, TWO_PI)
    # F rate (0x480d2c..0x480d6a)
    F_r = _mod((((F_1 - T * F_2R) + T2 * F_3R) * ARCSEC2RAD) * PER_DAY, TWO_PI)
    # D  (0x480d73..0x480dbc); his T^3 term is formed first and parked in a stack slot
    d3 = T3 * D_3
    D = _mod(((((T * D_1 + D_0) - T2 * D_2) + d3)) * ARCSEC2RAD, TWO_PI)
    # D rate (0x480dc5..0x480e08); T^2 term formed first
    d2r = T2 * D_3R
    D_r = _mod((((D_1 - T * D_2R) + d2r) * ARCSEC2RAD) * PER_DAY, TWO_PI)
    # Om (0x480e11..0x480e55)
    Om = _mod(((((OM_0 - T * OM_1) + T3 * OM_3) + T2 * OM_2)) * ARCSEC2RAD, TWO_PI)
    # Om rate (0x480e5e..0x480e9b): note +OM_1 (his sign)
    Om_r = _mod((((T * OM_2R + T2 * OM_3R) + OM_1) * ARCSEC2RAD) * PER_DAY, TWO_PI)
    return (l, lp, F, D, Om), (l_r, lp_r, F_r, D_r, Om_r)


def nut_rates(jd):
    """his 0x47b570.  Returns (dpsi, deps, dpsi_rate, deps_rate) in radians, final scaling
    (ARCSEC2RAD * x) * 1e-4 applied."""
    T = (jd - J2000) / DAYS_CENT                                   # 0x480550..0x480571
    (l, lp, F, D, Om), (l_r, lp_r, F_r, D_r, Om_r) = fund_args(T)
    dpsi = 0.0; deps = 0.0; dpsi_r = 0.0; deps_r = 0.0             # obj+0xc9f0..0xca08
    for (Ap, Bp, Ae, Be, ml, mlp, mF, mD, mOm) in NUT_TABLE:       # loop 0x4808e3..0x480acb
        arg = _mod((((mOm * Om + mD * D) + mF * F) + mlp * lp) + ml * l, TWO_PI)
        s = _fsin(arg)
        p = Bp * T + Ap
        dpsi = p * s + dpsi
        c = _fcos(arg)
        q = Be * T + Ae
        deps = q * c + deps
        arg_r = _mod((((mOm * Om_r + mD * D_r) + mF * F_r) + mlp * lp_r) + ml * l_r, TWO_PI)
        dpsi_r = ((Bp * s) / DAYS_CENT + (c * p) * arg_r) + dpsi_r
        deps_r = deps_r - ((Be * c) / DAYS_CENT + (q * s) * arg_r)
    dpsi   = (ARCSEC2RAD * dpsi) * E4                              # 0x480ad1..0x480b35
    deps   = (ARCSEC2RAD * deps) * E4
    dpsi_r = (ARCSEC2RAD * dpsi_r) * E4
    deps_r = (ARCSEC2RAD * deps_r) * E4
    return dpsi, deps, dpsi_r, deps_r
