"""
portable_pow.py -- pure float64 Python port of msvcrt pow(x, y)
(== the routine GPA4's Calculator uses for x^y and Cube Root pow(a, 1/3)).

Ported bit-for-bit from the machine code of msvcrt!pow (x64 build) by tracing
the exact SSE2 op-order and baking the exact double constants + lookup tables
read from the [rip+..] loads.  No ctypes / chip / mpmath at runtime -- just
IEEE-754 double arithmetic, which on 64-bit CPython maps 1:1 onto the SSE2
mulsd/addsd/subsd/divsd/sqrtsd (and the two 257- / 64-entry tables) the
library uses.

ALGORITHM (msvcrt, classic two-table pow):
  pow(x, y) = 2 ** ( y * log2(x) )      computed in high/low double-double form.

  * log2 phase (main path at powbase+0x51..):
      - split x into unbiased exponent E (double) and mantissa m in [0.5, 1).
      - a 257-entry breakpoint index `idx` selects reduction tables:
          LOG_A[idx], LOG_B[idx]  give the reduced argument  f = (mbp - m)*(A+B)
          LOG_C[idx], LOG_D[idx]  give log2 of the breakpoint (hi/lo)
      - a degree-6 poly in f produces the mantissa's log2 correction, then
        E*ln2(hi/lo) + tables reconstruct  log2(x) = (hi, lo) double-double.
      - that is multiplied by y (double-double x double-double) -> t = (t_hi,t_lo)
  * exp2 phase (powbase+0x246..):
      - n = round(t_hi * 92.3324826...); reduce r = t_hi - n*(ln2/64 hi/lo) + t_lo
      - degree-5 poly gives 2**r - 1 style value; tables EXP_A/EXP_B[n & 63]
        give 2**((n&63)/64) hi/lo; scale by 2**(n>>6) via exponent injection.

Special cases (y==0 ->1, x==1 ->1, integer-y sign/parity, inf/nan, x<=0,
overflow/underflow) are handled up front exactly as the library dispatches.

Verified bit-exact vs ctypes msvcrt.pow.  See __main__ for the harness and the
ACTUAL measured match count.

Data (all little-endian doubles / qwords) were dumped live from the running
msvcrt!pow via ctypes; offsets (relative to the pow entry) are kept in comments
for auditability.
"""

import math
import struct


# ------------------------------------------------------------------ bit utils
def _bits(f):
    return struct.unpack('<Q', struct.pack('<d', f))[0]


def _fb(b):
    return struct.unpack('<d', struct.pack('<Q', b & 0xFFFFFFFFFFFFFFFF))[0]


# ------------------------------------------------------------ scalar constants
# (offset comments are bytes from the pow entry point)
_BIAS_1023 = 0x00000000000003ff      # +1e470 psubq (exp field -> unbiased)
_MANT_MASK = 0x000fffffffffffff      # +1e460 mantissa mask
_HALF_BITS = 0x3fe0000000000000      # +1e4d0 / +1e4c0  (0.5 -> [0.5,1) form)
_MASKA = 0x000ff00000000000          # +1e3d8  index mask A
_MASKB = 0x0000080000000000          # +1e3e0  index mask B
_ABS_MASK = 0x7fffffffffffffff       # +1e580 andpd |.|

# log2 mantissa polynomial coefficients (Horner pieces), exact bits:
_C_16 = _fb(0x3fc5555555555555)      # +1e530  1/6
_C_13 = _fb(0x3fd5555555555555)      # +1e500  1/3
_C_02 = _fb(0x3fc999999999999a)      # +1e520  0.2
_C_05 = _fb(0x3fe0000000000000)      # +1e4f0  0.5
_C_025 = _fb(0x3fd0000000000000)     # +1e510  0.25
_LN2LO_M = _fb(0x3e6efa39ef35793c)   # +1e4a0  5.7699990475432854e-08
_LN2HI_M = _fb(0x3fe62e42e0000000)   # +1e490  0.6931471228599548
_SPLIT_HI = 0xfffffffff8000000       # +1e3f0  andpd hi-split mask (26-bit)

# exp2 phase constants:
_INVLN2_64 = _fb(0x40571547652b82fe)  # +20640  92.33248261689366  (64/ln2)
_LN2_64_HI = _fb(0x3f862e42f0000000)  # +20650  0.010830424260348082 (ln2/64 hi)
_LN2_64_LO = _fb(0xbdfdf473de6af278)  # +20660  -4.359010638708991e-10 (ln2/64 lo)
_E5 = _fb(0x3f56c16c16c16c17)        # +20670  1/720
_E5b = _fb(0x3f81111111111111)       # +20680  1/120
_E3 = _fb(0x3fa5555555555555)        # +20690  1/24
_E3b = _fb(0x3fc5555555555555)       # +206a0  1/6
_E1 = _fb(0x3fe0000000000000)        # +206b0  0.5
_ONE = _fb(0x3ff0000000000000)       # +1e4c0  1.0

_OVF = _fb(0x40f0000000000000)       # +20620  65536.0  (t*invln2 overflow gate)
_UNF = _fb(0xc0f0cc0000000000)       # +20630  -68800.0 (underflow gate)
_ECX_LIM = 0xfffffc02                # +205d0  (int) -1022  (subnormal gate)


# The six tables were dumped live from msvcrt!pow and are stored as raw
# little-endian qword bit patterns, decoded to doubles at import.
from _pow_tables import LOG_A_BITS, LOG_B_BITS, LOG_C_BITS, LOG_D_BITS, \
    EXP_A_BITS, EXP_B_BITS

_LOG_A = [_fb(b) for b in LOG_A_BITS]   # +1f5b0 reduction factor A[257]
_LOG_B = [_fb(b) for b in LOG_B_BITS]   # +1fdc0 reduction factor B[257]
_LOG_C = [_fb(b) for b in LOG_C_BITS]   # +1e590 log2(bp) hi[257]
_LOG_D = [_fb(b) for b in LOG_D_BITS]   # +1eda0 log2(bp) lo[257]
_EXP_A = [_fb(b) for b in EXP_A_BITS]   # +206c0 2^(j/64) hi[64]
_EXP_B = [_fb(b) for b in EXP_B_BITS]   # +208c0 2^(j/64) lo[64]


def _u32(x):
    return x & 0xFFFFFFFF


def _s32(x):
    x &= 0xFFFFFFFF
    return x - 0x100000000 if x & 0x80000000 else x


def _core(x, y):
    """
    Main compute path (powbase+0x4e..0x3a1): assumes x is finite, positive,
    normal, x != 1, and returns pow(x, y).  `sign_or` is applied by caller.
    Faithful register-level transcription.
    """
    bx = _bits(x)

    # ---- exponent E as double (xmm6) ----
    # xmm3 = bits>>0x34 ; psubq 0x3ff ; cvtdq2pd
    E = float((bx >> 0x34) - _BIAS_1023)   # cvtdq2pd of (int) low dword

    # ---- index (r8 -> idx) ----
    r8 = bx & _MASKA
    r9 = (bx & _MASKB) << 1
    r8 = (r8 + r9) & 0xFFFFFFFFFFFFFFFF
    stored = r8
    idx = r8 >> 0x2c                      # 0..256

    # ---- m in [0.5,1)  (xmm2)  and breakpoint mbp (xmm1) ----
    m = _fb((bx & _MANT_MASK) | _HALF_BITS)
    mbp = _fb(stored | _HALF_BITS)   # por only, no mantissa mask (matches code)

    return _core_split(x, E, idx, m, mbp, y)


def _core_split(x, E, idx, m, mbp, y):
    """Main path continuation from 0x3085 (shared by normal + subnormal x)."""
    # ---- near-1 branch decision: |x - 1| < 0.125  -> high-accuracy path ----
    # xmm7 = x ; subsd 1.0 (0x309a) ; andpd abs-mask [+1e448]=0x7fff.. (0x30b0);
    # comisd vs 0.125 [+1e413] (0x30d5) ; jb -> near-1 path (0x35b0).
    d1 = _fb(_bits(x - 1.0) & _ABS_MASK)       # |x - 1|
    if d1 < 0.125:
        x0t, x3t, x2, x1 = _log_near1(x, E, idx, mbp, m)
        return _tail(x0t, x3t, x2, x1, y)

    # xmm1 = mbp - m ; xmm4 = xmm1
    d0 = mbp - m
    # xmm5 = d0 * A ; xmm4 = d0 * B
    x5 = d0 * _LOG_A[idx]
    x4 = d0 * _LOG_B[idx]
    # xmm1 = x5 + x4  -> f
    f = x5 + x4
    x2 = f
    x0 = f
    # x5 currently = d0*A ; x7 = x4 (saved)
    x7 = x4

    # ---- log mantissa polynomial (0x3120..0x3174) ----
    # xmm3 = 1/6 ; xmm1 = 1/3
    p3 = _C_16
    p1 = _C_13
    p3 = p3 * x2          # mulsd xmm3,xmm2
    p1 = p1 * x2          # mulsd xmm1,xmm2
    x0 = x0 * x2          # xmm0 = f*f
    x5 = x5 - x2          # xmm5 = d0*A - f    (low part of reduced arg)
    x4b = x0              # xmm4 = xmm0 (f*f)
    p3 = p3 + _C_02       # +0.2
    p1 = p1 + _C_05       # +0.5
    x4b = x4b * x0        # xmm4 = (f*f)^2 = f^4
    p3 = p3 * x2          # *f
    p1 = p1 * x0          # *f^2
    p3 = p3 + _C_025      # +0.25
    x7 = x7 + x5          # xmm7 = x4(=d0*B) + (d0*A - f)  low reduced part
    p3 = p3 * x4b         # * f^4
    p1 = p1 + p3          # xmm1 = poly
    p1 = p1 + x7          # xmm1 += low reduced part -> full mantissa log poly

    # ---- combine with exponent + breakpoint natural log (0x3178..0x31bf) ----
    # (accumulator is ln(x), not log2; ln2 hi/lo tables applied to E.)
    x5 = _LN2LO_M * E     # xmm5 = ln2lo * E                     (0x187)
    x0t = _LOG_C[idx]     # xmm0 = LOG_C[idx]                    (0x18b)
    x5 = x5 - p1          # xmm5 = ln2lo*E - poly                (0x191)
    x3t = _LOG_D[idx]     # xmm3 = LOG_D[idx]                    (0x195)
    x3t = x3t + x5        # xmm3 = LOG_D + (ln2lo*E - poly)      (0x19b)  = low term
    x1 = x3t              # xmm1 = xmm3                          (0x19f)
    x3t = x3t - x2        # xmm3 = low - f                       (0x1a3)
    x7 = _LN2HI_M * E     # xmm7 = ln2hi * E                     (0x1af)
    x0t = x0t + x7        # xmm0 = LOG_C + ln2hi*E               (0x1b3)  = hi0
    # rejoin the near-1 path here (both feed x0t, x3t, x2, x1 into _tail):
    return _tail(x0t, x3t, x2, x1, y)


def _tail(x0t, x3t, x2, x1, y):
    """
    Shared reconstruction from the rejoin point 0x31b7: forms full ln(x),
    hi/lo splits, double-double multiply by y, then the exp2 phase + scaling.
    x0t = hi0 (=xmm0), x3t = low-f term (=xmm3), x2 = low (=xmm2),
    x1 = low term (=xmm1).
    """
    hi0 = x0t             # xmm7 = xmm0 (saved)                  (0x1b7)
    x0t = x0t + x3t       # xmm0 = hi0 + (low - f)               (0x1bb)  = full ln
    full = x0t            # xmm5 = xmm0 (saved)                  (0x1bf)

    # ---- hi/lo split of ln(x) and multiply by y (0x31c3..0x3242) ----
    L_hi = _fb(_bits(x0t) & _SPLIT_HI)   # andpd hi-split            (0x1c3)
    yb = _bits(y)
    yhi = _fb((yb & _SPLIT_HI))          # rax = y & split           (0x1d0 / 0x201)
    x2 = x2 + x3t         # xmm2 = f + (low-f) = low                  (0x1d7)
    x7 = hi0 - full       # xmm7 = hi0 - full                        (0x1db)
    x1 = x1 - x2          # xmm1 = lowterm - low                     (0x1df)
    x7 = x7 + x3t         # xmm7 += (low - f)                        (0x1e3)
    x5r = full - L_hi     # xmm5 = full - L_hi   (hi residue)        (0x1e7)
    x7 = x7 + x1          # xmm7 += xmm1                             (0x1f9)
    x7 = x7 + x5r         # xmm7 = L_lo                              (0x1fd)
    L_lo = x7
    ylo = y - yhi         # xmm4 = y - yhi                           (0x20a)

    # double-double multiply (L_hi + L_lo) * (yhi + ylo):
    x3m = ylo             # xmm3 = ylo                               (0x20e)
    x5m = L_lo            # xmm5 = L_lo                              (0x212)
    x6m = L_hi            # xmm6 = L_hi                              (0x216)
    x3m = x3m * L_lo      # xmm3 = ylo * L_lo                        (0x21a)
    x4m = ylo * L_hi      # xmm4 = ylo * L_hi                        (0x21e)
    x5m = x5m * yhi       # xmm5 = L_lo * yhi                        (0x222)
    x6m = x6m * yhi       # xmm6 = L_hi * yhi   (dominant)           (0x226)
    x1m = x6m             # xmm1 = xmm6                              (0x22a)
    x3m = x3m + x4m       #                                          (0x22e)
    x3m = x3m + x5m       # xmm3 = low sum                          (0x232)
    x1m = x1m + x3m       # xmm1 = t_hi                             (0x236)
    t_hi = x1m
    x6m = x6m - x1m       # xmm6 = (L_hi*yhi) - t_hi                 (0x23e)
    x6m = x6m + x3m       # xmm6 = t_lo                             (0x242)
    t_lo = x6m

    # ================= exp2 phase (0x3246..) =================
    x7 = _INVLN2_64 * t_hi        # xmm7 = t_hi * (64/ln2)
    # overflow/underflow gates (comisd)
    if x7 > _OVF:
        return _overflow(y)
    if x7 < _UNF:
        return _underflow(y)
    # n = cvtpd2dq(xmm7)  (round to nearest, ties-to-even)
    n = _cvtpd2dq(x7)
    x1e = float(n)                # cvtdq2pd
    x2e = _LN2_64_HI * x1e        # xmm2 = n * ln2/64 hi
    ecx = n & 0xFFFFFFFF
    eax = 0x3f & ecx              # j = n & 63
    x0e = t_hi - x2e              # xmm0 = t_hi - n*hi
    x1e = x1e * _LN2_64_LO        # xmm1 = n * ln2/64 lo
    x2e = x0e
    ecx2 = _s32(ecx - eax)
    k = ecx2 >> 6                 # sar ecx,6  -> arithmetic shift  (n>>6)
    x2e = x2e + x1e               # xmm2 = (t_hi - n*hi) + n*lo
    x2e = x2e + t_lo              # xmm2 += t_lo   -> r (reduced exponent arg)
    r = x2e
    x1p = r
    # degree-5 poly (0x32c9..0x332e)
    p0 = _E1                      # 0.5
    p3p = _E3                     # 1/24
    p4p = _E5                     # 1/720
    x1p = x1p * r                 # xmm1 = r*r
    p0 = p0 * r
    p3p = p3p * r
    p4p = p4p * r
    x5p = x1p                     # xmm5 = r*r
    x1p = x1p * r                 # xmm1 = r*r*r = r^3
    p0 = p0 + _ONE                # 0.5*r + 1
    p3p = p3p + _E3b              # 1/24*r + 1/6
    x5p = x5p * x1p               # xmm5 = r^2 * r^3 = r^5
    p4p = p4p + _E5b              # 1/720*r + 1/120
    p0 = p0 * r                   # (0.5r+1)*r
    p3p = p3p * x1p               # (1/24 r + 1/6)*r^3
    p4p = p4p * x5p               # (1/720 r + 1/120)*r^5
    p3p = p3p + p4p
    p0 = p0 + p3p                 # xmm0 = full 2^r - 1 approx  (call P)
    P = p0

    # reconstruct: table[j] * (1 + P) then scale by 2^k  (0x3341..)
    x5r = _EXP_B[eax]
    x1r = _EXP_A[eax]
    x5r = x5r * P
    x1r = x1r * P
    x5r = x5r + _EXP_B[eax]
    x1r = x1r + x5r
    x1r = x1r + _EXP_A[eax]
    mant = x1r                    # xmm0 = xmm1 = mantissa (2^(j/64) * (1+P))

    # ---- integer scale by 2^k via exponent injection (0x3a1..) ----
    # After 'sub ecx,eax; sar ecx,6' the 32-bit ecx holds k, ZERO-EXTENDED into
    # the 64-bit rcx.  Then 'add rcx,0x3ff; shl rcx,0x34' (mask to 64 bits) forms
    # the scale double's bit pattern.  The overflow test compares rcx to +inf.
    kz = k & 0xFFFFFFFF                      # zero-extended 32-bit k in rcx
    rcx = ((kz + 0x3FF) & 0xFFFFFFFFFFFFFFFF) << 0x34
    rcx &= 0xFFFFFFFFFFFFFFFF
    scale_is_inf = (rcx == 0x7FF0000000000000)   # cmp rcx,inf ; je 0x33b0

    # cmovle r9d, ecx  if (signed) k <= -1022  -> subnormal slow path
    r9 = 0
    if _s32(kz) <= _s32(_ECX_LIM):
        r9 = kz

    if scale_is_inf:
        return _scale_big(mant, y)           # je 0x33b0 : overflow branch
    if r9 != 0:
        return _scale_small(mant, kz, y, t_hi)  # jne 0x33d0 : subnormal branch

    scale = _fb(rcx)
    return mant * scale                      # sign OR'd by caller


_C_17 = _fb(0x3fc2492492492494)   # +1e540  1/7  (near-1 poly lead coeff)


def _log_near1(x, E, idx, mbp, m):
    """
    High-accuracy near-1 log reduction (msvcrt 0x35b0..0x36da), taken when
    |x - 1| < 0.125.  Faithful register transcription; returns (x0t, x3t, x2,
    x1) at the rejoin point 0x31b7.  Uses the same LOG_C/LOG_D tables.
    Entry regs: xmm0=xmm1=mbp, xmm2=m, xmm6=E.
    """
    x0 = mbp              # xmm0 = xmm1 (=mbp)                         (0x630)
    x1 = mbp - m          # xmm1 = mbp - m                            (0x634)
    x4 = x1               # xmm4 = xmm1                               (0x638)
    # r9,rdx still point at LOG_A/LOG_B from the main-path lea's (0x15d/0x164):
    x3 = _LOG_A[idx]      # xmm3 = [r9+r8*8]  (LOG_A)                 (0x63c)
    x3 = x3 + _LOG_B[idx] # xmm3 += [rdx+r8*8] (LOG_B) = A+B recip    (0x642)
    x4 = x4 * x3          # xmm4 = (mbp-m)*(A+B)                      (0x648)
    x4 = _fb(_bits(x4) & _SPLIT_HI)   # andpd hi-split               (0x64c)
    x5 = x4               # xmm5 = xmm4 (hi)                          (0x654)
    x4 = x4 * x0          # xmm4 = hi * mbp                           (0x658)
    x1 = x1 - x4          # xmm1 = (mbp-m) - hi*mbp                   (0x65c)
    x1 = x1 * x3          # xmm1 *= (A+B)                             (0x660)
    x7 = x1               # xmm7 = xmm1  (lo)                         (0x664)
    x1 = x1 + x5          # xmm1 = lo + hi   = w  (reduced arg)       (0x668)
    x2 = x1               # xmm2 = xmm1 (=w)                          (0x66c)
    x0 = x1               # xmm0 = xmm1 (=w)                          (0x670)
    # ---- degree poly in w (two Horner chains xmm3, xmm1) ----
    p3 = _C_17            # xmm3 = 1/7                                (0x67b)
    p1 = _C_025           # xmm1 = 0.25                               (0x683)
    p3 = p3 * x2          # xmm3 = 1/7 * w                            (0x68b)
    p1 = p1 * x2          # xmm1 = 0.25 * w                           (0x68f)
    x0 = x0 * x2          # xmm0 = w*w                                (0x693)
    x4 = x0               # xmm4 = xmm0 (=w^2)                        (0x697)
    p3 = p3 + _C_16       # + 1/6                                     (0x69b)
    p1 = p1 + _C_13       # + 1/3                                     (0x6a3)
    x4 = x4 * x0          # xmm4 = w^2 * w^2 = w^4                    (0x6ab)
    p3 = p3 * x2          # * w                                       (0x6af)
    p1 = p1 * x2          # * w                                       (0x6b3)
    p3 = p3 + _C_02       # + 0.2                                     (0x6b7)
    p3 = p3 * x2          # * w                                       (0x6bf)
    p1 = p1 * x0          # * w^2                                     (0x6c3)
    p3 = p3 * x4          # * w^4                                     (0x6c7)
    x2 = x5               # xmm2 = xmm5 (=hi)                         (0x6cb)
    x0 = x7               # xmm0 = xmm7 (=lo)                         (0x6cf)
    x0 = x0 * x0          # xmm0 = lo^2                               (0x6d3)
    x0 = x0 * _C_05       # xmm0 = 0.5 * lo^2                         (0x6d7)
    x5 = x5 * x7          # xmm5 = hi * lo                            (0x6df)
    x5 = x5 + x0          # xmm5 += 0.5*lo^2                          (0x6e3)
    x5 = x5 + x7          # xmm5 += lo    (= low correction)          (0x6e7)
    x0 = x2               # xmm0 = xmm2 (=hi)                         (0x6eb)
    x7 = x2               # xmm7 = xmm2 (=hi)                         (0x6ef)
    x0 = x0 * x0          # xmm0 = hi^2                               (0x6f3)
    x0 = x0 * _C_05       # xmm0 = 0.5 * hi^2                         (0x6f7)
    x4b = x0              # xmm4 = xmm0                               (0x6ff)
    x2 = x2 + x0          # xmm2 = hi + 0.5*hi^2                      (0x703)
    x7 = x7 - x2          # xmm7 = hi - (hi + 0.5*hi^2)              (0x707)
    x7 = x7 + x4b         # xmm7 += 0.5*hi^2   (renorm residue)       (0x70b)
    p3 = p3 + x7          # xmm3 += residue                          (0x70f)
    x4c = _LN2LO_M        # xmm4 = ln2lo                             (0x713)
    p1 = p1 + p3          # xmm1 += xmm3                             (0x71b)
    x4c = x4c * E         # xmm4 = ln2lo * E                          (0x71f)
    p1 = p1 + x5          # xmm1 += xmm5   = full low term            (0x72a)
    x4c = x4c + _LOG_D[idx]   # xmm4 = ln2lo*E + LOG_D[idx]          (0x72e)
    x4c = x4c - p1        # xmm4 -= xmm1                             (0x734)
    x3r = x4c             # xmm3 = xmm4                              (0x738)
    x1r = x4c             # xmm1 = xmm4                              (0x73c)
    x3r = x3r - x2        # xmm3 = xmm4 - xmm2  (= low - f  analogue) (0x740)
    x0r = _LOG_C[idx]     # xmm0 = LOG_C[idx]                        (0x744)
    x7r = _LN2HI_M        # xmm7 = ln2hi                             (0x74a)
    x7r = x7r * E         # xmm7 = ln2hi * E                          (0x752)
    x0r = x0r + x7r       # xmm0 = LOG_C + ln2hi*E   = hi0            (0x756)
    # jmp 0x31b7 -> rejoin with x0=x0r(hi0), x3=x3r, x2=x2, x1=x1r
    return x0r, x3r, x2, x1r


def _cvtpd2dq(v):
    """SSE cvtpd2dq: convert double to int32 with round-to-nearest-even."""
    # values here are bounded well within int32
    import math as _m
    f = _m.floor(v)
    diff = v - f
    if diff < 0.5:
        n = int(f)
    elif diff > 0.5:
        n = int(f) + 1
    else:  # tie -> even
        fi = int(f)
        n = fi if (fi & 1) == 0 else fi + 1
    return n


# ---- rare-path helpers (over/underflow, subnormal result) ------------------
# These correspond to the msvcrt tails at 0x3460/0x3480 (t*64/ln2 out of the
# [-68800,65536] gate -> guaranteed under/overflow) and 0x33b0/0x33d0 (the
# 2^k scale is +inf, or k <= -1022 so the result is subnormal / underflows).
# msvcrt is a correctly-rounded library: the value it returns for these is the
# IEEE-correct  mant * 2^k  with overflow->+inf, underflow->+0, and subnormals
# rounded to nearest-even.  math.ldexp implements exactly that rounding, so we
# reproduce the returned VALUE bit-exactly (the CRT additionally sets errno,
# which is not part of the returned double).  Sign for negative-x/odd-y is
# applied by the public pow() wrapper.

def _overflow(y):
    return math.inf          # 0x3480/0x39e0: r11 = inf | sign


def _underflow(y):
    return 0.0               # 0x3460/0x39e0: r11 = 0 | sign


def _scale_big(mant, y):
    # 0x33b0: rcx-scale was +inf.  comisd mant,1.0 ; jae -> overflow(inf).
    # Otherwise mant < 1 and 2^k with k just below the inf threshold: the true
    # product mant*2^k is the largest finite range -> reconstruct via ldexp.
    if abs(mant) >= 1.0:
        return math.inf
    # k here is the inf-threshold exponent (0x400) minus the bias; the exact
    # value is mant scaled by 2^1024.  Represent through two ldexp steps.
    return math.ldexp(mant, 1024)


def _scale_small(mant, kz, y, t_hi):
    # 0x33d0..: k <= -1022 -> result subnormal / underflow.  msvcrt does NOT use
    # true ldexp rounding here; it multiplies `mant` by a raw subnormal scale
    # 2^cl built as the bit pattern (1 << cl), which flushes/rounds the library's
    # own way.  Faithful transcription of 0x33d0/0x3400/0x3440:
    k = _s32(kz)
    # 0x33d0: r11 = k if mant >= 1.0 else 0 ; if r11 == -1022 use the already
    # formed rcx scale (kz+0x3ff exponent) -- but kz<=-1022 means that path is
    # the exact 2^-1022*mant boundary.
    r11 = k if abs(mant) >= 1.0 else 0
    if r11 == _s32(_ECX_LIM):        # == -1022
        rcx = ((kz + 0x3FF) & 0xFFFFFFFFFFFFFFFF) << 0x34
        return mant * _fb(rcx & 0xFFFFFFFFFFFFFFFF)
    # 0x3400: if (signed) t_hi_bits > -744.0346.. threshold -> smallest subnormal
    # (0x3440 returns 0x1 = 5e-324, scaled by mant then re-checked at 0x3b10).
    tb = _bits(t_hi)
    tb_signed = tb - (1 << 64) if tb & (1 << 63) else tb
    thr = _bits(_fb(0xC0874046DFEFD9D0))     # -744.0346068132731 bit pattern
    thr_signed = thr - (1 << 64) if thr & (1 << 63) else thr
    if tb_signed > thr_signed:
        # 0x3440: load the constant smallest subnormal (0x1 = 5e-324) DIRECTLY
        # (no mant multiply); sign OR'd by caller.
        return _fb(0x1)
    # 0x3400 main: cl = k + 0x432 (1074) ; clamp to 0 if negative ; 1<<cl
    cl = (k + 0x432)
    if cl < 0:
        cl = 0
    scaleq = (1 << (cl & 0x3F)) & 0xFFFFFFFFFFFFFFFF
    return mant * _fb(scaleq)


# ------------------------------------------------------------ public entry
def pow(x, y):
    x = float(x)
    y = float(y)
    bx = _bits(x)
    by = _bits(y)
    ax = bx & 0x7FFFFFFFFFFFFFFF
    ay = by & 0x7FFFFFFFFFFFFFFF

    # ==== special cases, in the C99/msvcrt dispatch order ====
    # pow(x, +-0) = 1  for ANY x (incl nan)                        (je 0x36f0)
    if ay == 0:
        return 1.0
    # pow(1, y) = 1  for ANY y (incl nan, +-inf)                   (cmp x,1)
    if bx == 0x3FF0000000000000:
        return 1.0
    # pow(x, 1) = x                                                (cmp y,1)
    if by == 0x3FF0000000000000:
        return x
    # nan propagation (x or y nan, and not covered above)
    if ax > 0x7FF0000000000000:
        return x + x
    if ay > 0x7FF0000000000000:
        return y + y

    y_is_int, y_is_odd = _int_parity(y)

    # ---- y == +-inf ----
    if ay == 0x7FF0000000000000:
        # depends on |x| vs 1  (pow(-1,+-inf)=1 already: |x|==1 -> 1)
        if ax == 0x3FF0000000000000:
            return 1.0
        gt1 = ax > 0x3FF0000000000000
        if (y > 0) == gt1:      # (|x|>1 and y=+inf) or (|x|<1 and y=-inf)
            return math.inf
        return 0.0

    # ---- x == +-inf ----
    if ax == 0x7FF0000000000000:
        if bx >> 63:            # -inf
            if y > 0:
                return -math.inf if y_is_odd else math.inf
            return -0.0 if y_is_odd else 0.0
        else:                   # +inf
            return math.inf if y > 0 else 0.0

    # ---- x negative (finite, incl -0) ----
    if bx >> 63:
        if ax == 0:             # x == -0
            if y < 0:
                return -math.inf if y_is_odd else math.inf
            return -0.0 if y_is_odd else 0.0
        if not y_is_int:
            return -math.nan    # domain error -> negative qnan (0xfff8..)
        mag = pow(-x, y)
        return -mag if y_is_odd else mag

    # ---- x == +0 ----
    if ax == 0:
        return math.inf if y < 0 else 0.0

    # ---- normal / subnormal positive finite x, finite y ----
    if (bx >> 52) & 0x7FF == 0:
        return _core_subnormal(x, y)

    return _core(x, y)


def _core_subnormal(x, y):
    # msvcrt path 0x34a0: multiply mantissa into normal range, then continue.
    # Emulate by normalizing and letting _core handle, adjusting exponent.
    # msvcrt renorm (0x34a0): xmm2 = bits(x) | 1.0 ; xmm2 -= 1.0  -> a normal
    # number `xr` in [0,1) holding x's significand ; E = (bits(xr)>>0x34) - 0x7fd.
    # It then continues the main path (0x3085) using this renormalized mantissa
    # and index, but the ORIGINAL x's bits for the index/mantissa masks are the
    # renormalized ones.  We reproduce by building the normalized double and
    # running the shared log tail with the corrected E.
    bx = _bits(x)
    xr = _fb(bx | 0x3FF0000000000000) - 1.0   # normalized significand carrier
    bxr = _bits(xr)
    E = float((bxr >> 0x34) - 0x7FD)
    idx_bits = bxr
    r8 = idx_bits & _MASKA
    r9 = (idx_bits & _MASKB) << 1
    stored = (r8 + r9) & 0xFFFFFFFFFFFFFFFF
    idx = stored >> 0x2c
    m = _fb((bxr & _MANT_MASK) | _HALF_BITS)
    mbp = _fb(stored | _HALF_BITS)
    return _core_split(xr, E, idx, m, mbp, y)


def _int_parity(y):
    """Return (is_integer, is_odd_integer) for double y, matching CRT logic."""
    by = _bits(y)
    exp = (by >> 52) & 0x7FF
    if exp == 0:
        # subnormal or 0 -> not an odd integer; 0 handled elsewhere
        return (y == 0.0, False)
    e = exp - 0x3FF
    if e < 0:
        return (False, False)          # |y| < 1, nonzero -> not integer
    if e >= 52:
        return (True, False)           # huge -> even integer
    # bit position of the units place within mantissa
    mant = by & 0x000FFFFFFFFFFFFF
    frac_bits = 52 - e
    frac_mask = (1 << frac_bits) - 1
    if mant & frac_mask:
        return (False, False)          # has fractional part
    # integer; is it odd?  the units bit is bit `frac_bits`
    if frac_bits == 0:
        # exponent >=52 already handled; here e==52 -> units bit is implicit 1
        is_odd = True
    else:
        is_odd = bool((mant >> frac_bits) & 1)
        if frac_bits == 52:
            # e==0 -> value in [1,2); integer only if ==1.0 (mant==0) -> odd
            is_odd = (mant == 0)
    return (True, is_odd)


if __name__ == '__main__':
    import ctypes
    import random

    mv = ctypes.CDLL('msvcrt')
    mv.pow.restype = ctypes.c_double
    mv.pow.argtypes = [ctypes.c_double, ctypes.c_double]

    def ref(a, b):
        return mv.pow(ctypes.c_double(a), ctypes.c_double(b))

    def bit(f):
        return struct.unpack('<Q', struct.pack('<d', f))[0]

    random.seed(2024)
    inputs = []
    # (1) primary domain: x in [0.001,1000], y in [-10,10]   (>= 200000)
    for _ in range(200000):
        inputs.append((random.uniform(0.001, 1000.0), random.uniform(-10.0, 10.0)))
    # (2) cube-root: x in [1,1e7], y = 1/3
    for _ in range(30000):
        inputs.append((random.uniform(1.0, 1e7), 1.0 / 3.0))
    # (3) near-1 high-accuracy path (|x-1| < 0.125), large |y|
    for _ in range(20000):
        inputs.append((1.0 + random.uniform(-0.12, 0.12) * 10 ** random.uniform(-6, 0),
                       random.uniform(-10, 10) * 10 ** random.uniform(0, 2)))
    # (4) subnormal / overflow results
    for _ in range(20000):
        x = random.uniform(1.5, 700.0)
        inputs.append((x, random.uniform(-1090, 1200) / math.log2(x)))
    # (5) negative x with integer exponents (sign/parity)
    for _ in range(20000):
        inputs.append((-random.uniform(0.001, 1000.0), float(random.randint(-30, 30))))
    # (6) edges: 0, +-1, inf, nan, subnormal, huge; y in {0,1,ints,halves,1/3,inf,nan}
    vals = [0.0, -0.0, 1.0, -1.0, 2.0, -2.0, 0.5, -0.5, 3.0, -3.0, 10.0, -10.0,
            0.001, 1000.0, math.inf, -math.inf, math.nan, 1e-320, -1e-320,
            1e308, -1e308, 1.5, -1.5, 2.5, 4.0, 7.0, 100.0, -100.0]
    ys = [0.0, -0.0, 1.0, -1.0, 2.0, 3.0, -2.0, -3.0, 0.5, -0.5, 1.0/3.0,
          -1.0/3.0, 2.5, 10.0, -10.0, math.inf, -math.inf, math.nan, 4.0, 7.0,
          -1074.0, -1075.0, 1074.0]
    for x in vals:
        for y in ys:
            inputs.append((x, y))

    total = miss = 0
    misses = []
    for (x, y) in inputs:
        total += 1
        try:
            got = pow(x, y)
        except Exception as e:
            got = ('ERR', repr(e))
        exp = ref(x, y)
        if isinstance(got, tuple):
            miss += 1
            if len(misses) < 30:
                misses.append((x, y, got, exp))
            continue
        if math.isnan(got) and math.isnan(exp):
            continue                       # nan==nan (value); sign of nan ignored
        if bit(got) != bit(exp):
            miss += 1
            if len(misses) < 30:
                misses.append((x, y, got, exp, hex(bit(got)), hex(bit(exp))))

    print("total=%d  bit_exact=%d  miss=%d" % (total, total - miss, miss))
    for m in misses:
        print("  MISS", m)
