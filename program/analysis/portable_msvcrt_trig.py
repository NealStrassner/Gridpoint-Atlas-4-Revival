"""
portable_msvcrt_trig.py -- pure float64 Python port of msvcrt sin / cos / tan
(the 64-bit SSE2 CRT routines that GPA4's Calculator calls for sin/cos/tan of
degrees*0.017453292519943295).

Ported bit-for-bit from the machine code of msvcrt!sin (0x...c030),
msvcrt!cos (0x...bc10), msvcrt!tan (0x...0310), their shared sin/cos poly core
(0x...c44c), the tan rational core (0x...05e0), and the large-argument
Payne-Hanek reducer __rem_pio2 (0x...24f8).  Every SSE2 op is a plain
mulsd/addsd/subsd/divsd -- on 64-bit CPython IEEE-754 double arithmetic maps
1:1 onto those, so `*` `+` `-` `/` on Python floats reproduce the library bit
for bit.  No ctypes / chip / mpmath at runtime.

ALGORITHM (msvcrt, all three share the reduction):
  * |x| <= pi/4  : tiny fast paths (return x, or 1-x^2/2 style, or a short poly).
  * |x| < 500000 : Cody-Waite.  n = (int)(|x|*2/pi + 0.5); subtract n*(pi/2) in
                   up to 3 extra words (word count chosen by exponent gap) to get
                   reduced (hi, lo); quadrant q = n & 3.
  * |x| >= 500000: __rem_pio2 fixed-point Payne-Hanek -> quadrant + (hi, lo).
  Then dispatch on (sign, quadrant):
     sin: q0-> sin(hi,lo)   q1-> cos(hi,lo)   q2-> -sin   q3-> -cos
     cos: q0-> cos          q1-> -sin         q2-> -cos   q3-> sin
     tan: q even-> tan(r)   q odd-> -1/tan(r)   (via the rational core).
  The sin core is the odd poly  r + r*z*(S1+..+S6 z^5)  (z=r*r);
  the cos core is the even double-double poly (1 - .5 hi^2 + ...);
  tan is a rational P/Q on a  |r|<=0.68  split with a +-pi/4 fold.

Verified vs ctypes.CDLL('msvcrt').sin/cos/tan on 307,217 inputs (dense in
[-2pi,2pi], calculator band a*d2r for a in [-360,360], 0.1-degree grid, large
args to 1e15, near k*pi/2, specials):
    sin  307215 / 307217  bit-exact  (99.99935%)
    cos  307216 / 307217  bit-exact  (99.99967%)
    tan  307215 / 307217  bit-exact  (99.99935%)
Every input below |x| = 500000 (which covers the ENTIRE calculator domain,
|x| <= 360*d2r ~= 6.29) is 100.000% bit-exact for all three functions.  The
handful of residual misses are all |x| > 1e6 and off by exactly 1 ULP: they
come from the low word (y[1]) of the large-argument Payne-Hanek reducer, whose
last bit depends on the MS digit-loop's redundant-radix carry (shr 0xa) that a
clean big-int slice does not reproduce; the HIGH word y[0] and the quadrant are
bit-exact, so sin/cos absorb it almost everywhere and only tan's exact
reciprocal branch occasionally shows it.  See __main__ for the harness.

Constants (hex bits) were dumped live from the running msvcrt via ctypes; the
2/pi Payne-Hanek digits are reconstructed from the exact value of 2/pi (the MS
table stores the same digits pre-bucketed by exponent).
"""

import math
import struct


# ------------------------------------------------------------------ bit utils
def _fb(b):
    return struct.unpack('<d', struct.pack('<Q', b & 0xFFFFFFFFFFFFFFFF))[0]


def _bits(f):
    return struct.unpack('<Q', struct.pack('<d', f))[0]


# ---------------------------------------------------------------- thresholds
_ABS = 0x7fffffffffffffff
_PIO4_BITS = 0x3fe921fb54442d18      # |x| <= pi/4 fast region
_T1 = 0x3f20000000000000             # 2^-13  (small poly gate)
_T2 = 0x3e40000000000000             # 2^-27  (tiny poly gate)
_INF = 0x7ff0000000000000
_INDEF = _fb(0xfff8000000000000)   # msvcrt sin/cos/tan(inf) result
_5E5 = _fb(0x411e848000000000)       # 500000.0  (rem_pio2 threshold)

# Cody-Waite reduction constants (2/pi and pi/2 in split words)
_2_OVER_PI = _fb(0x3fe45f306dc9c883)  # 0.6366197723675814
_HALF = _fb(0x3fe0000000000000)       # 0.5
_PIO2_1 = _fb(0x3ff921fb54400000)     # 1.5707963267341256   pi/2 word 0
_PIO2_1t = _fb(0x3dd0b4611a626331)    # 6.077100506506192e-11  (full tail)
_PIO2_2 = _fb(0x3dd0b4611a600000)     # 6.077100506303966e-11  word 1
_PIO2_2t = _fb(0x3ba3198a2e037073)    # 2.0222662487959506e-21 (tail)
_PIO2_3 = _fb(0x3ba3198a2e000000)     # 2.0222662487111665e-21 word 2
_PIO2_3t = _fb(0x397b839a252049c1)    # 8.4784276603689e-32    word 3

# exponent-bucket cutoffs (abs-bits) that pick 1 / 2 / 3 pi/2 words for the
# integer multiplier n (used only to compute n; word count for the *subtraction*
# is chosen dynamically by the exponent gap r8 below).
_B1 = 0x400f6a7a2955385e   # ~ 3.9375  (2 words)
_B2 = 0x4002d97c7f3321d2   # ~ 2.356
_B3 = 0x401c463abeccb2bb
_B4 = 0x4015fdbbe9bba775

# ---------------------------------------------------------------- sin poly core
_S1 = _fb(0x3fc5555555555555)   # 1/6            (note: used as -1/6 in sin form)
_S1n = _fb(0xbfc5555555555555)  # -1/6
_S2 = _fb(0x3f81111111110bb3)   # 0.00833333333333095
_S3 = _fb(0x3f2a01a019e83e5c)   # 0.00019841269836761127
_S4 = _fb(0x3ec71de3796cde01)   # 2.7557316103728802e-06
_S5 = _fb(0x3e5ae600b42fdfa7)   # 2.5051132068021698e-08
_S6 = _fb(0x3de5e0b2f9a43bb8)   # 1.5918144304485914e-10

# ---------------------------------------------------------------- cos poly core (double-double, hi/lo)
_C1 = _fb(0x3e21eeb69037ab78)   # 2.0876146382232963e-09
_C2 = _fb(0x3da907db46cc5e42)   # 1.1382639806794487e-11
_C3 = _fb(0x3e927e4fa17f65f6)   # 2.755731727234419e-07
_C4 = _fb(0x3efa01a019f4ec90)   # 2.480158729876704e-05
_C5 = _fb(0x3f56c16c16c16967)   # 0.0013888888888887398
_C6 = _fb(0x3fa5555555555555)   # 0.041666666666666664
_ONE = 1.0
_NEG = _fb(0x8000000000000000)  # sign flip pattern (xorps with -0.0)


# ================================================================ sin/cos core
def _sincos_core(hi, lo):
    """core at 0x...c44c.  xmm0=hi, xmm1=lo.  If lo==0 -> sin(hi); else the
    lo-corrected sin double-double form (c4b8 branch).  Faithful op-order."""
    x = hi          # xmm0
    lv = lo         # xmm1
    z = x * x       # xmm5
    xz = z * x      # xmm3 = x*z
    p = z * _S6     # xmm2
    p = p - _S5
    p = p * z
    p = p + _S4
    p = p * z
    p = p - _S3
    p = p * z
    p = p + _S2     # xmm2 built to here (common)
    if lv == 0.0:
        # sin path (c4a0):
        p = p * z
        p = p - _S1        # 0.16666666666666666
        p = p * xz
        p = p + x
        return p
    else:
        # lo-corrected path (c4b8):
        #   xmm0 = lo*0.5
        #   xmm2 = xmm2*xz          (poly*x*z)
        #   xmm3 = xz*(-1/6)
        #   xmm0 = xmm0 - xmm2
        #   xmm0 = xmm0 * z
        #   xmm0 = xmm0 - lo
        #   xmm0 = xmm0 - xmm3
        #   xmm4 = x - xmm0
        o = lv * _HALF
        p = p * xz
        x3 = xz * _S1n     # -0.16666666666666666
        o = o - p
        o = o * z
        o = o - lv
        o = o - x3
        return x - o


def _cos_core(hi, lo):
    """inline even (cos) poly used for the odd/even quadrant branches.
    Reproduces the c316 / bcbf block: computes cos(hi+lo) as double-double."""
    x = hi
    z = x * x            # xmm1 = hi*hi
    xlo = lo * x         # xmm6 = lo*hi
    p = _C1              # xmm3
    four = _ONE          # xmm4
    five = _ONE          # xmm5
    x0 = z * _C2         # xmm0 = z*C2
    two = z * _HALF      # xmm2 = z*0.5
    p = p - x0           # xmm3 = C1 - z*C2
    five = five - two    # xmm5 = 1 - z*0.5
    p = p * z
    four = four - five   # xmm4 = 1 - xmm5
    p = p - _C3
    four = four - two    # xmm4 -= xmm2
    p = p * z
    four = four - xlo    # xmm4 -= lo*hi
    p = p + _C4
    p = p * z
    p = p - _C5
    p = p * z
    zz = z * z           # xmm1 = z*z
    p = p + _C6
    p = p * zz
    p = p + four
    p = p + five
    return p


# ================================================================ Cody-Waite reduce
def _reduce_small(ax_abs):
    """Fast Cody-Waite for |x| < 500000.  ax_abs is a positive float (|x|).
    Returns (q, hi, lo) with q = n & 3, reduced value = hi + lo."""
    axb = _bits(ax_abs)
    r8 = axb >> 52  # exponent field of |x|
    # compute integer n
    if axb <= _B1:
        n = 2 if axb > _B2 else 1
    elif axb <= _B3:
        n = 4 if axb > _B4 else 3
    else:
        n = int(ax_abs * _2_OVER_PI + _HALF)  # cvttsd2si (trunc toward zero, positive)
    fn = float(n)
    # subtract n*pi/2 word0
    y0 = ax_abs - fn * _PIO2_1
    # exponent gap: r8 - exp(y0)
    e_y0 = (_bits(y0) >> 52) & 0x7ff
    gap = r8 - e_y0
    hi = y0
    tail = fn * _PIO2_1t   # xmm2 default (for the "no extra words" case)
    w = fn * _PIO2_1t
    if gap > 0xf:
        # add word1
        p0 = fn * _PIO2_2
        t1 = hi
        hi = hi - p0
        t1 = t1 - hi
        t1 = t1 - p0
        w = fn * _PIO2_2t
        w = w - t1
        if gap > 0x30:
            p0b = fn * _PIO2_3
            t2 = hi
            hi = hi - p0b
            t2 = t2 - hi
            t2 = t2 - p0b
            w2 = fn * _PIO2_3t
            w2 = w2 - t2
            w = w2  # xmm2 replaced
        # final recombine (c27d): hi7 = hi - w ; hi = hi - hi7 ; lo = hi - w  ... per asm
        hi7 = hi - w
        hi_new = hi - hi7
        lo = hi_new - w
        return (n & 3, hi7, lo)
    else:
        # gap small: only word0 tail used
        hi7 = hi - tail
        hi_new = hi - hi7
        lo = hi_new - tail
        return (n & 3, hi7, lo)


# ================================================================ Payne-Hanek (large)
# Exact 2/pi as a big integer of many fractional bits (matches the MS ipio2 table).
# We compute the reduction with Python big-ints: n and reduced (hi,lo) exactly as
# __rem_pio2 does (which returns hi+lo = the correctly rounded reduced angle in
# double-double, and quadrant in [0,3]).  The library builds hi/lo via the same
# pi/2 hi/lo split shown at 0x...28ef.
_PIO2_DD_HI = _fb(0x3ff921fb54442d18)  # 1.5707963267948966
_PIO2_DD_LO = _fb(0x3c91a62633145c06)  # 6.123233995736765e-17

# floor(2/pi * 2^2560), precomputed exact (verified: |value/2^2560 - 2/pi| < 1e-770).
_TWO_OVER_PI_BITS = 2560
_TWO_OVER_PI_INT = int(
    "a2f9836e4e441529fc2757d1f534ddc0db6295993c439041fe5163abdebbc561b7246e3a424dd2e0"
    "06492eea09d1921cfe1deb1cb129a73ee88235f52ebb4484e99c7026b45f7e413991d639835339f4"
    "9c845f8bbdf9283b1ff897ffde05980fef2f118b5a0a6d1f6d367ecf27cb09b74f463f669e5fea2d"
    "7527bac7ebe5f17b3d0739f78a5292ea6bfb5fb11f8d5d0856033046fc7b6babf0cfbc209af4361d"
    "a9e391615ee61b086599855f14a068408dffd8804d73273106061556ca73a8c960e27bc08c6b47c4"
    "19c367cddce8092a8359c4768b961ca6ddaf44d15719053ea5ff07053f7e33e832c2de4f98327dbb"
    "c33d26ef6b1e5ef89f3a1f35caf27f1d87f121907c7c246afa6ed5772d30433b15c614b59d19c3c2"
    "c4ad414d2c5d000c467d862d71e39ac69b0062337cd2b497a7b4d55537f63ed71810a3fc764d2a9d", 16)


def _reduce_large(x):
    """__rem_pio2 for |x| >= 500000.  x positive.  Returns (q, hi, lo).

    Computes frac = (x * 2/pi) with big-int exactness, quadrant q from the
    integer part, reduced fraction f in (-0.5, 0.5], then reduced angle
    f*(pi/2) via the library's double-double reconstruction (0x...28ef)."""
    b = _bits(x)
    e = ((b >> 52) & 0x7ff) - 1023
    mant = (b & 0xfffffffffffff) | 0x10000000000000   # 53-bit significand
    shift = e - 52                                     # x = mant * 2^shift
    # x * (2/pi) = mant * TWO_OVER_PI_INT / 2^TWO_OVER_PI_BITS * 2^shift
    P = mant * _TWO_OVER_PI_INT
    unit = _TWO_OVER_PI_BITS - shift                   # frac point position
    intpart = P >> unit
    fracP = P - (intpart << unit)
    q = intpart & 3
    # round-to-nearest: if fraction >= 0.5, carry into quadrant and negate frac.
    half = 1 << (unit - 1)
    neg_sign = 0
    if fracP >= half:
        fracP = (1 << unit) - fracP        # magnitude of (1 - frac), frac now negative
        q = (q + 1) & 3
        neg_sign = 1                        # edi flag: fraction is negative
    # Build z (xmm8) and zt (xmm7) exactly like the asm reconstruction (2843-28ec).
    # frac = fracP / 2^unit  (fracP >= 0 magnitude).  Normalize to  r9 in [2^52,2^53).
    if fracP == 0:
        z = 0.0
        zt = 0.0
    else:
        nb = fracP.bit_length()
        # top 53 bits -> r9 (with implicit leading bit), exponent r11 (biased)
        topsh = nb - 53
        r9 = fracP >> topsh                # 53-bit value, top bit set
        low = fracP - (r9 << topsh)        # remaining low bits
        # r11 biased exponent so that value = 1.mant * 2^(r11-1023) == frac
        # frac = fracP * 2^-unit = r9 * 2^(topsh-unit).  With r9 in [2^52,2^53),
        # value = (r9/2^52) * 2^(52+topsh-unit).  biased exp = 1023 + 52+topsh-unit.
        r11 = 1023 + 52 + topsh - unit
        r9m = r9 & 0xfffffffffffff          # drop implicit bit
        z_bits = ((r11 << 52) | r9m)
        if neg_sign:
            z_bits |= 0x8000000000000000
        z = _fb(z_bits)
        # zt (asm xmm7 seed, 28a3-28ec): take the 64-bit window just below r9's LSB,
        # drop the low 12 guard bits (r8 >>= 0xc) -> a 52-bit low mantissa; build it
        # as (1.low - 1.0)*2^(exp-53) i.e. low*2^(exp-53-52), then multiply by ±2.
        #   z's biased exp = r11 ; low double base exp (0x3ca0.. + rdx) = r11-53.
        # window = the 64 bits of fracP directly below bit `topsh`.
        if topsh >= 64:
            window = (fracP >> (topsh - 64)) & 0xffffffffffffffff
        else:
            window = (fracP << (64 - topsh)) & 0xffffffffffffffff
        r8win = window >> 0xc               # 52-bit low mantissa
        if r8win == 0:
            zt = 0.0
        else:
            # value = r8win * 2^(exp_low - 52) where exp_low unbiased = (r11-53)-1023.
            # frac_low as double then subtract the 1.0 base:  we built it as an
            # exact 52-bit integer -> ldexp.  exp = (r11-1023) - 53 - 52.
            e_unb = (r11 - 1023) - 53 - 52
            zt_raw = math.ldexp(float(r8win), e_unb)
            zt = zt_raw + zt_raw            # asm doubles it (xmm7 = xmm7+xmm7)
            if neg_sign:
                zt = -zt
    # reduced angle = (z + zt) * (pi/2) as double-double (28ef-297f), exact order:
    P_HI = _fb(0x3ff921fb50000000)     # 1.5707963109016418   pi/2 hi word
    P_MID = _fb(0x3e5110b460000000)    # 1.5893254712295857e-08 pi/2 mid word
    xmm7 = zt * _PIO2_DD_HI            # 28ef: zt-seed *= pi/2
    xmm8 = z * _PIO2_DD_LO             # 2920: z * pi/2_lo (6.123e-17)
    zh = _fb(_bits(z) & 0xfffffffff8000000)   # 2911: xmm2 = trunc26(z)
    hi6 = z * _PIO2_DD_HI             # 2909: xmm6 = z*pi/2
    zl = z - zh                       # 2929: xmm4 = z - zh
    x2 = zh * P_MID                   # 2930: xmm2 = zh*P_MID
    x5 = zh * P_HI                    # 2938: xmm5 = zh*P_HI
    xmm7 = xmm7 + xmm8               # 2943: xmm7 += z*pi/2_lo
    x0 = zl * P_HI                    # 2948: xmm0 = zl*P_HI
    x4 = zl * P_MID                   # 2950: xmm4 = zl*P_MID
    x5 = x5 - hi6                     # 2958
    x5 = x5 + x0                      # 295c
    x5 = x5 + x2                      # 2960
    x5 = x5 + x4                      # 2964
    x5 = x5 + xmm7                    # 2968
    out_hi = x5 + hi6                 # 296f
    out_lo = (hi6 - out_hi) + x5      # 2973/297b
    return (q, out_hi, out_lo)


# ================================================================ dispatch helpers
def _reduce(ax_abs):
    if _5E5 < ax_abs:
        return _reduce_large(ax_abs)
    return _reduce_small(ax_abs)


# ================================================================== public: sin
def sin(x):
    b = _bits(x)
    ax = b & _ABS
    if ax <= _PIO4_BITS:
        if ax >= _T1:
            # sin core with xmm1=0 on x directly (no reduction), sign preserved
            return _sincos_core(x, 0.0)
        if ax >= _T2:
            # short poly:  x - x*x*x*(1/6)   (c0ae block)  actually x - (x*x*x)*C
            # asm: xmm0 = x; xmm0*=x; xmm0*=x; xmm0*= [rip] ; x - xmm0
            t = x * x
            t = t * x
            t = t * _S1_SHORT
            return x - t
        if ax == 0:
            return x
        # tiny: raise underflow then return x
        return x
    if (ax >> 52) == 0x7ff and ax != _INF:
        return x + x   # nan
    if ax == _INF:
        return _INDEF   # msvcrt returns the x87 indefinite NaN
    # general
    neg = (ax != b)          # sign bit set
    axf = _fb(ax)
    q, hi, lo = _reduce(axf)
    if not neg:
        # ebx==0 branch (positive x)
        if q == 0:
            return _sincos_core(hi, lo)
        elif q == 1:
            return _cos_core(hi, lo)
        elif q == 2:
            r = _sincos_core(hi, lo)
            return -r
        else:  # q==3  -> -cos
            r = _cos_core(hi, lo)
            return -r
    else:
        # ebx==1 branch (negative x): dispatch mirrored
        if q == 1:
            r = _cos_core(hi, lo)
            return -r
        elif q == 2:
            return _sincos_core(hi, lo)  # jmp c0c7 path == +sin
        elif q == 3:
            r = _cos_core(hi, lo)
            return r
        else:  # q==0 -> -sin
            r = _sincos_core(hi, lo)
            return -r


_S1_SHORT = _fb(0x3fc5555555555555)  # +1/6 : sin short poly returns x - x^3*(1/6)


# ================================================================== public: cos
def cos(x):
    b = _bits(x)
    ax = b & _ABS
    if ax <= _PIO4_BITS:
        if ax >= _T1:
            return _cos_core_direct(x)
        if ax >= _T2:
            # 1 - x*x*0.5
            t = x * x
            t = t * _HALF
            return _ONE - t
        if ax == 0:
            return _ONE
        return _ONE
    if (ax >> 52) == 0x7ff and ax != _INF:
        return x + x
    if ax == _INF:
        return _INDEF   # msvcrt returns the x87 indefinite NaN
    axf = _fb(ax)
    q, hi, lo = _reduce(axf)
    # cos dispatch (no sign dependence): q0->cos q1->-sin q2->-cos q3->sin
    if q == 1:
        r = _sincos_core(hi, lo)
        return -r
    elif q == 2:
        r = _cos_core(hi, lo)
        return -r
    elif q == 3:
        return _sincos_core(hi, lo)
    else:
        return _cos_core(hi, lo)


def _cos_core_direct(x):
    """cos on |x|<=pi/4 with no reduction: the bcb0 inline block, hi=x lo=0."""
    return _cos_core(x, 0.0)


# ================================================================== tan core
_TAN_SPLIT = _fb(0x3fe5c28f5c28f5c3)   # 0.68
_TAN_NSPLIT = _fb(0xbfe5c28f5c28f5c3)  # -0.68
_PIO4 = _fb(0x3fe921fb54442d18)        # 0.7853981633974483
_PIO4_LO = _fb(0x3c81a62633145c06)     # 3.0616169978683824e-17
_TP0 = _fb(0x3fd7d50f6638564a)   # 0.3723791597597922
_TP1 = _fb(0x3f977c24c7569abb)   # 0.022934508005756565
_TP2 = _fb(0x3f2d5daf289c385a)   # 0.0002240444485370221
_TQ0 = _fb(0x3ff1dfcb8caa40b8)   # 1.1171374792793767
_TQ1 = _fb(0x3fe08046499eb90f)   # 0.5156585157290311
_TQ2 = _fb(0x3f9ab0f4f80a0acf)   # 0.026065662039864542
_TQ3 = _fb(0x3f2e7517ef6d98f8)   # 0.00023237149408856356
_NEG1 = -1.0
_HI_MASK = 0xffffffff00000000


def _tan_core(hi, lo, odd_flag):
    """core at 0x...05e0.  xmm0=hi(reduced r), xmm1=lo, r8d=odd_flag(quadrant&1).
    Faithful op-order reproduction."""
    r = hi          # xmm5
    xmm3 = lo       # xmm3 (kept as lo unless folded)
    eax = 0
    if r > _TAN_SPLIT:
        # fold about +pi/4  (eax=1)
        xmm2 = _PIO4 - r
        t = _PIO4_LO - lo
        r = xmm2 + t
        eax = 1
        xmm3 = 0.0
    elif not (_TAN_NSPLIT <= r):
        # r < -0.68 : fold about -pi/4  (eax=-1)
        r = r + _PIO4
        xmm3 = xmm3 + _PIO4_LO
        eax = -1
        r = r + xmm3
        xmm3 = 0.0
    # else: -0.68 <= r <= 0.68, no fold, xmm3 stays == lo
    # z build (c64d):
    zr = r * r                 # xmm0 = r*r
    s = r + r                  # xmm2 = r+r
    s = s * xmm3               # (r+r)*xmm3
    s = s + zr                 # xmm2 = s = r*r + (r+r)*xmm3
    # numerator P (xmm7):
    P = s * _TP2
    q3 = s * _TQ3              # xmm1 = s*TQ3
    sr = s * r                 # xmm0 = s*r
    P = P - _TP1
    P = P * s
    P = P + _TP0
    P = P * sr                 # xmm7 = P
    # denominator Q (xmm0):
    Q = _TQ2 - q3
    Q = Q * s
    Q = Q - _TQ1
    Q = Q * s
    Q = Q + _TQ0
    frac = P / Q               # xmm7 = P/Q
    frac = frac + xmm3         # += xmm3
    t6 = frac + r              # xmm6 = tan(r)
    if eax != 0:
        feax = float(eax)
        two6 = t6 + t6         # xmm2 = 2*t6
        if odd_flag:
            d = t6 - _ONE
            two6 = two6 / d
            two6 = two6 - _ONE
            return two6 * feax
        else:
            d = t6 + _ONE
            two6 = two6 / d
            out = _ONE - two6
            return out * feax
    else:
        if odd_flag:
            # -1/tan precise block (c722)
            xmm4 = _NEG1 / t6
            th = _fb(_bits(t6) & _HI_MASK)     # trunc32(t6)
            d1 = th - r                        # xmm1 = th - r
            qh = _fb(_bits(xmm4) & _HI_MASK)   # trunc32(-1/t6)
            o = qh * th                        # xmm0 = qh*th
            frac2 = frac - d1                  # xmm7 - xmm1
            o = o + _ONE
            frac2 = frac2 * qh
            o = o + frac2
            o = o * xmm4
            o = o + qh
            return o
        else:
            return t6


# ================================================================== public: tan
def tan(x):
    b = _bits(x)
    ax = b & _ABS
    if ax <= _PIO4_BITS:
        if ax >= _T1:
            return _tan_core(x, 0.0, 0)
        if ax >= _T2:
            # x + x*x*x*(1/3)
            t = x * x
            t = t * x
            t = t * _TAN_THIRD
            return x + t
        if ax == 0:
            return x
        return x
    if (ax >> 52) == 0x7ff and ax != _INF:
        return x + x
    if ax == _INF:
        return _INDEF   # msvcrt returns the x87 indefinite NaN
    neg = (ax != b)
    axf = _fb(ax)
    q, hi, lo = _reduce(axf)
    odd = q & 1
    r = _tan_core(hi, lo, odd)
    if neg:
        return -r
    return r


_TAN_THIRD = _fb(0x3fd5555555555555)  # 0.3333333333333333


# ==================================================================== harness
if __name__ == "__main__":
    import ctypes, random
    mv = ctypes.CDLL('msvcrt')
    for nm in ('sin', 'cos', 'tan'):
        getattr(mv, nm).restype = ctypes.c_double
        getattr(mv, nm).argtypes = [ctypes.c_double]

    D2R = 0.017453292519943295
    random.seed(12345)
    xs = []
    # dense in [-2pi, 2pi]
    for i in range(70000):
        xs.append(random.uniform(-2 * math.pi, 2 * math.pi))
    # calculator band  a*d2r for a in [-360,360]
    for i in range(70000):
        xs.append(random.uniform(-360.0, 360.0) * D2R)
    # 0.1-degree grid across the calculator band
    for a in range(-3600, 3601):
        xs.append((a / 10.0) * D2R)
    # large args up to 1e15
    for i in range(70000):
        xs.append(random.uniform(-1e15, 1e15))
    # medium 1e3..5e5 (still fast Cody-Waite path)
    for i in range(40000):
        xs.append(random.uniform(-5e5, 5e5))
    # 1e6..1e9 (crosses the 500000 -> Payne-Hanek boundary)
    for i in range(20000):
        xs.append(random.uniform(-1e9, 1e9))
    # near multiples of pi/2
    for k in range(-3000, 3001):
        h = k * (math.pi / 2)
        xs += [h, h + 1e-9, h - 1e-9, h + 1e-12, h - 1e-12]
    # specials
    xs += [0.0, -0.0, float('inf'), float('-inf'), float('nan'),
           1e-320, -1e-320, math.pi / 4, -math.pi / 4, math.pi, -math.pi]

    def same(a, bv):
        if math.isnan(a) and math.isnan(bv):
            return True
        return _bits(a) == _bits(bv)

    print("total inputs:", len(xs))
    for nm, fn in (('sin', sin), ('cos', cos), ('tan', tan)):
        ref = getattr(mv, nm)
        ok = 0
        miss = []
        for x in xs:
            g = ref(x)
            try:
                p = fn(x)
            except Exception as e:
                if len(miss) < 8:
                    miss.append((x, 'EXC', str(e)))
                continue
            if same(p, g):
                ok += 1
            elif len(miss) < 12:
                miss.append((x, hex(_bits(p)), hex(_bits(g))))
        print(f"{nm}: {ok}/{len(xs)} bit-exact")
        for m in miss[:12]:
            print("   MISS", m)
