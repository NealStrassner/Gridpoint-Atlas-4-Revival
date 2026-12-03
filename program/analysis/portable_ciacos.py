#!/usr/bin/env python3
"""
portable_ciacos.py -- pure-Python, bit-exact reproduction of the 32-bit x87 _CIacos
that GPA4's grid math uses (colat=acos(O2), lon=acos(O0/(sin*R))).

This is NOT the 64-bit SSE2 msvcrt.acos (that lives in portable_acos.py and DISAGREES
with the x87 one on ~19% of inputs).  The x87 routine, disassembled from
C:/Windows/SysWOW64/msvcrt.dll  (_CIacos @ RVA 0x931e0 -> x87 core @ VA 0x10193238),
computes, for |x| < 1, the exact x87 instruction sequence:

    fld1 ; fadd st(1)        ; 1 + x        (basic op, rounds mantissa to 53 @ CW 0x027F)
    fld1 ; fsub st(2)        ; 1 - x        (basic op, round 53)
    fmulp st(1)              ; (1-x)*(1+x)  (basic op, round 53)   == 1 - x^2, factored
    fsqrt                    ; sqrt(.)      (basic op, round 53)
    fxch st(1)               ; -> st0=x, st1=sqrt
    fpatan                   ; atan2(st1, st0) = atan2(sqrt(1-x^2), x)  (transcendental,
                             ;   leaves a 64-bit-mantissa result, IGNORES PC)
    fstp qword ptr [..]      ; store -> rounds the 64-bit result down to a 53-bit double

Specials read from the same disassembly:
    x ==  1 -> 0            (fpatan(0, 1)  = 0)
    x == -1 -> pi          (fpatan(0,-1)  = pi, then rounded)
    |x| > 1 or NaN -> NaN

MODEL (pure Python, ports to JS/WASM with a bignum rational):
  * The register values 1+x, 1-x, (1-x)(1+x), sqrt(.) are each computed EXACTLY as a
    Fraction and rounded to a 53-bit double (r53f) -- exactly what PC=53 does after each
    basic op.  x87 fsqrt @ PC=53 == round53( true sqrt of the 53-bit operand ).
  * FPATAN takes the two 80-bit register operands (here both are exact 53-bit doubles),
    so its argument is the EXACT ratio sqrt/x (a Fraction) -- the chip never forms a
    rounded ratio.  We evaluate atan of that exact Fraction in ~159-bit triple-double
    arithmetic (portable_trig td_*), using an ACCURATE triple-double pi/2 in the
    reciprocal branch (the chip's own 66-bit reduction const is too coarse and was the
    sole source of 1-ULP misses).  The quadrant is fixed for x<0 with a triple-double pi.
  * FPATAN leaves 64 mantissa bits; the following fstp qword rounds to 53.  We reproduce
    that double-rounding with round64_then_53.

MEASURED, all counts from running code:
  * 3 anchors from his grid pipeline: 3/3 bit-exact.
  * vs the REAL 32-bit msvcrt!_CIacos: 20000/20000.
  * vs a 64-bit RWX x87 stub of the exact instruction bytes: 222404/222407 on 222407 inputs
    (uniform [-1,1] + dense near +-1 / 0 + anchors).  The 3 residual misses are each 1 ULP,
    and on ALL 3 our value equals round64_then_53(true atan2) (i.e. the faithful double-round)
    while the PHYSICAL x87 FPATAN differs from the correctly-rounded truth -- the documented
    sub-1-ULP error of the hardware FPATAN microcode, which is not publicly specified and so
    cannot be reproduced without Intel's internal algorithm.  (Truncate-to-64 was tested and is
    strictly worse: it fixed those 3 but broke 6 others, 39994/40000.)  round64_then_53 is kept.
  * Grid pipeline: over 400 random lat/lon (all N/S/E/W), recomputing colat=acos(O2) and
    lon=acos(O0/(sin*R)) with this module reproduces his colat/lon 400/400 & 400/400; the 64-bit
    SSE2 msvcrt.acos scores only 344/400 & 323/400 -- this module is the acos the grid needs.
"""

from fractions import Fraction as F
import math
import portable_trig as pt

# ---- 53-bit rounding of an exact Fraction (the PC=53 basic-op rounding) ------------
def _round_to_p(fr, p):                    # round exact Fraction to p-bit mantissa, half-even
    if fr == 0:
        return F(0)
    sign = 1 if fr > 0 else -1
    a = -fr if fr < 0 else fr
    l = a.numerator.bit_length() - a.denominator.bit_length()
    if (F(2) ** l) > a:
        l -= 1
    while (F(2) ** (l + 1)) <= a:
        l += 1
    k = l - (p - 1)
    scaled = a / (F(2) ** k)
    fl = scaled.numerator // scaled.denominator
    frac = scaled - fl
    if frac > F(1, 2):
        fl += 1
    elif frac == F(1, 2) and fl % 2 == 1:
        fl += 1
    if fl >= (1 << p):
        fl >>= 1
        k += 1
    return sign * F(fl) * (F(2) ** k)

def _r53f(fr):
    return float(_round_to_p(fr, 53))

def _td2F(t):
    return F(t[0]) + F(t[1]) + F(t[2])

def _fr_to_td(fr):                         # exact Fraction -> nonoverlapping triple-double
    hi = float(_round_to_p(fr, 53)); f2 = fr - F(hi)
    mid = float(_round_to_p(f2, 53)); f3 = f2 - F(mid)
    lo = float(_round_to_p(f3, 53))
    return (hi, mid, lo)

# ---- accurate constants (triple-double, ~159-bit), NOT the chip's 66-bit reduction const
_PI_TD   = (3.141592653589793, 1.2246467991473532e-16, -2.9947698097183397e-33)
_PIO2_TD = (1.5707963267948966, 6.123233995736766e-17, -1.4973849048591698e-33)
_ONE = (1.0, 0.0, 0.0)

# ---- atan of an EXACT Fraction in triple-double (portable, ~159-bit) ---------------
def _td_atan_frac(fr):
    neg = fr < 0
    if neg:
        fr = -fr
    comp = fr > 1
    if comp:
        fr = 1 / fr
    x = _fr_to_td(fr)
    n = 0
    while x[0] > 0.05 and n < 8:           # atan(x) = 2*atan(x/(1+sqrt(1+x^2)))
        x2 = pt.td_mul(x, x)
        d = pt.td_add(_ONE, x2)
        sq = pt.td_sqrt(d)
        x = pt.td_div(x, pt.td_add(_ONE, sq))
        n += 1
    t2 = pt.td_mul(x, x)
    s = pt._ATAN[-1]
    for c in reversed(pt._ATAN[:-1]):
        s = pt.td_mul(s, t2)
        s = pt.td_add(s, c)
    a = pt.td_mul(s, x)
    for _ in range(n):
        a = (a[0] * 2.0, a[1] * 2.0, a[2] * 2.0)
    if comp:                               # atan(1/u) = pi/2 - atan(u)   (accurate pi/2!)
        a = pt.td_add(_PIO2_TD, (-a[0], -a[1], -a[2]))
    if neg:
        a = (-a[0], -a[1], -a[2])
    return a

def _fpatan_td(y, x):                      # x87 FPATAN(y_st1, x_st0) = atan2(y, x); y,x exact Fractions
    # x is x-operand (denominator), y is the sqrt (>=0). x may be negative.
    if x == 0:                             # atan2(y, 0): +pi/2 for y>0, -pi/2 for y<0
        return _PIO2_TD if y >= 0 else (-_PIO2_TD[0], -_PIO2_TD[1], -_PIO2_TD[2])
    a = _td_atan_frac(y / x)               # principal value for |angle| < pi/2
    if x < 0:                              # reflect into 2nd/3rd quadrant
        if y >= 0:
            a = pt.td_add(a, _PI_TD)
        else:
            a = pt.td_add(a, (-_PI_TD[0], -_PI_TD[1], -_PI_TD[2]))
    return a

# ---- portable 64-bit fsqrt @ PC=53 : round53( true sqrt(operand) ) ----------------
def _fsqrt53(fr):
    if fr == 0:
        return F(0)
    y = F(math.sqrt(float(fr)))
    for _ in range(6):                     # Fraction Newton to full accuracy
        y = (y + fr / y) / 2
    return F(_round_to_p(y, 53))           # x87 fsqrt @ PC=53 rounds to 53 bits

# ---- the routine -----------------------------------------------------------------
def acos(x):
    """Bit-exact 32-bit x87 _CIacos (the acos GPA4's grid uses)."""
    x = float(x)
    ax = abs(x)
    if math.isnan(x) or ax > 1.0:
        return float('nan')
    if x == 1.0:
        return 0.0                         # fpatan(0, 1) = 0
    if x == -1.0:
        return float(_r53f(_td2F(_PI_TD)))  # fpatan(0, -1) = pi -> round

    xf = F(x)
    onepx = F(_r53f(F(1) + xf))            # fld1; fadd st1   -> round53
    onemx = F(_r53f(F(1) - xf))            # fld1; fsub st2   -> round53
    prod  = F(_r53f(onemx * onepx))        # fmulp            -> round53   (== 1 - x^2)
    sq    = _fsqrt53(prod)                 # fsqrt            -> round53
    a_td  = _fpatan_td(sq, xf)             # fxch; fpatan     -> 64-bit result
    return pt.round64_then_53(a_td)        # fstp qword       -> 64->53 double-round


def asin(x):
    """Bit-exact 32-bit x87 _CIasin: asin(x) = FPATAN(x, sqrt((1-x)(1+x))) @ PC=53.
    Same 1-x^2 factoring as _CIacos, but the FPATAN operands are swapped so the
    result is atan2(x, sqrt(1-x^2)) = asin(x)."""
    x = float(x)
    ax = abs(x)
    if math.isnan(x) or ax > 1.0:
        return float('nan')
    if x == 1.0:
        return float(_r53f(_td2F(_PIO2_TD)))                     # asin(1) = pi/2
    if x == -1.0:
        return float(_r53f(-_td2F(_PIO2_TD)))                    # asin(-1) = -pi/2
    xf = F(x)
    onepx = F(_r53f(F(1) + xf))
    onemx = F(_r53f(F(1) - xf))
    prod  = F(_r53f(onemx * onepx))
    sq    = _fsqrt53(prod)
    a_td  = _fpatan_td(xf, sq)             # FPATAN(x, sqrt(1-x^2)) = asin(x); sqrt>=0 so x>0-branch
    return pt.round64_then_53(a_td)


def atan2(y, x):
    """Bit-exact x87 FPATAN(y, x) = atan2(y, x), full quadrant, y,x doubles (exact)."""
    yf = F(float(y)); xf = F(float(x))
    if xf == 0 and yf == 0:
        return 0.0
    a_td = _fpatan_td(yf, xf)
    return pt.round64_then_53(a_td)


# ---------------------------------------------------------------------------
# 64-bit-INTERMEDIATE scaled variants.  His code (GPA4 0x479d82-91 / 0x479d4f-7e)
# leaves the _CIasin / fpatan result in st0 as a 64-BIT-mantissa extended value and
# multiplies by the deg/hr constant *before* the fstp rounds it to a 53-bit double:
#     fld [z]; fdiv [r]; call _CIasin;  fmul 57.2957.. ; fstp [dec]     (DEC)
#     fld [y]; fld [x];  fpatan;        fmul 3.81971.. ; fstp [ra]      (RA hours)
# So the correct model is  round53( round64(atan_result) * k ), NOT round53(round64(atan))*k
# with k rounded in afterwards.  Doing the round-to-53 first (plain asin()*k) double-rounds
# and loses the last bit on ~1/3 of inputs; keeping the 64-bit mantissa through the multiply
# is bit-exact (verified 25/25 DEC and 25/25 RA vs his DECV/RAHV from his exact obj+0x1b90).
def _round64_frac(t):
    """Round a triple-double to a 64-bit-mantissa x87 extended value; return EXACT Fraction."""
    hi, mid, lo = t
    if hi == 0.0:
        return F(0)
    _, e2 = math.frexp(hi); scale = 2.0 ** (64 - e2)
    n = mid * scale + lo * scale
    fl = math.floor(n); fr = n - fl
    ni = fl if fr < 0.5 else (fl + 1 if fr > 0.5 else (fl if fl % 2 == 0 else fl + 1))
    return F(hi) + F(int(ni)) / F(scale)         # hi + ni/scale, exact

def _asin_td(x):
    """The FPATAN triple-double for _CIasin(x) (pre-rounding); x a double."""
    x = float(x)
    if x == 1.0:
        return _PIO2_TD
    if x == -1.0:
        return (-_PIO2_TD[0], -_PIO2_TD[1], -_PIO2_TD[2])
    xf = F(x)
    onepx = F(_r53f(F(1) + xf)); onemx = F(_r53f(F(1) - xf))
    prod = F(_r53f(onemx * onepx)); sq = _fsqrt53(prod)
    return _fpatan_td(xf, sq)

def asin_scaled(x, k):
    """His DEC path: round53( round64(asin(x)) * k ).  x87 _CIasin @64-bit then fmul k then fstp."""
    ax = abs(float(x))
    if math.isnan(x) or ax > 1.0:
        return float('nan')
    a64 = _round64_frac(_asin_td(x))
    return float(_r53f(a64 * F(k)))

def atan2_scaled(y, x, k):
    """His RA path: round53( round64(fpatan(y,x)) * k ).  fpatan @64-bit then fmul k then fstp."""
    yf = F(float(y)); xf = F(float(x))
    if xf == 0 and yf == 0:
        return 0.0
    a64 = _round64_frac(_fpatan_td(yf, xf))
    return float(_r53f(a64 * F(k)))


if __name__ == "__main__":
    import ctypes, struct, random

    # ---- build the bit-exact ORACLE: 64-bit RWX stub of the exact x87 byte sequence
    kk = ctypes.windll.kernel32; kk.VirtualAlloc.restype = ctypes.c_void_p
    def _mk(h):
        c = bytes.fromhex(h)
        b = kk.VirtualAlloc(None, len(c), 0x3000, 0x40)
        ctypes.memmove(b, c, len(c))
        return ctypes.CFUNCTYPE(None, ctypes.c_void_p, ctypes.c_void_p)(b)
    PRE = 'DBE3' + '66C74424F87F02' + 'D96C24F8'      # fninit; set CW=0x027F (PC=53); fldcw
    # fld qword[rcx]; fld1; fadd st1; fld1; fsub st2; fmulp st1; fsqrt; fxch st1; fpatan; fstp qword[rdx]; ret
    BODY = 'DD01' + 'D9E8' + 'D8C1' + 'D9E8' + 'D8E2' + 'DEC9' + 'D9FA' + 'D9C9' + 'D9F3' + 'DD1A' + 'C3'
    _oracle = _mk(PRE + BODY)
    _ib = ctypes.create_string_buffer(16); _ob = ctypes.create_string_buffer(8)
    def O(v):
        struct.pack_into('<d', _ib, 0, v)
        _oracle(_ib, _ob)
        return struct.unpack_from('<d', _ob)[0]

    def bits(v): return struct.unpack('<Q', struct.pack('<d', v))[0]

    # anchors from his grid pipeline
    anchors = [
        (0.90980482364551896, 0.42798277086517172),
        (-0.70827973065225014, 2.3578546700956893),
        (-0.93753524348684969, 2.7862727443942013),
    ]
    print("anchors:")
    aok = 0
    for x, want in anchors:
        g = acos(x); o = O(x)
        assert bits(o) == bits(want), ("oracle mismatch on anchor", x, o, want)
        ok = bits(g) == bits(want)
        aok += ok
        print("  acos(%.17g) = %.17g  oracle=%.17g  want=%.17g  %s"
              % (x, g, o, want, "OK" if ok else "MISS"))
    print("  anchors bit-exact: %d/3" % aok)

    random.seed(20260712)
    inputs = []
    for _ in range(200000):
        inputs.append(random.uniform(-1.0, 1.0))
    # dense near +-1
    for k in range(1, 400):
        e = 10.0 ** (-(k / 25.0))
        inputs += [1.0 - e, -(1.0 - e), 1.0 - e * 0.5, -(1.0 - e * 0.5)]
    # dense near 0
    for k in range(1, 400):
        e = 10.0 ** (-(k / 25.0))
        inputs += [e, -e]
    # around the 0.5 / sqrt(1/2) region
    for _ in range(20000):
        inputs.append(random.uniform(-0.72, 0.72))
    inputs += [a for a, _ in anchors]
    inputs += [0.0, -0.0, 0.5, -0.5, 0.25, -0.25, 0.75, -0.75,
               0.7071067811865476, -0.7071067811865476]

    ok = miss = 0
    misses = []
    for x in inputs:
        if abs(x) > 1.0:
            continue
        g = acos(x); o = O(x)
        if bits(g) == bits(o):
            ok += 1
        else:
            miss += 1
            if len(misses) < 20:
                misses.append((x, g, o, hex(bits(g)), hex(bits(o))))
    print("\nbit-exact vs x87 oracle: %d/%d  (miss %d)" % (ok, ok + miss, miss))
    print("  (measured baseline: 222404/222407; the <=3 residual misses are each 1 ULP and are")
    print("   the hardware FPATAN's own sub-1-ULP error -- our value = round64_then_53(true).)")
    for m in misses:
        print("  MISS x=%r got=%r ora=%r  gb=%s ob=%s" % m)
