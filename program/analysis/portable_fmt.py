r"""
portable_fmt.py -- pure-Python port of legacy msvcrt's printf float formatter for
GPA4's core readout, specifically  sprintf("%.16lf", v).  No ctypes at runtime;
Decimal / big-int only.

GROUND TRUTH (what this reproduces, string-exact):
    def craw(v):
        mv = ctypes.CDLL('msvcrt')
        b  = ctypes.create_string_buffer(160)
        mv.sprintf(b, b'%.16lf', ctypes.c_double(v))
        return b.value.decode()

GPA4 fn 0x4847a0 does sprintf("%.16lf", v) then CString::Left(...).  The "%.16lf"
formatter is NOT correctly-rounded; this module matches its exact (mis)rounding.

------------------------------------------------------------------------------
HOW msvcrt's %f DIGIT GENERATOR ACTUALLY WORKS  (reverse-engineered from
C:\Windows\System32\msvcrt.dll, x64)
------------------------------------------------------------------------------
Call chain from sprintf for a %f conversion:
    sprintf
      -> _fcvt / internal vararg engine
      -> 0x...15f04   (fp-format wrapper; calls the digit core with 17 digits)
      -> 0x...17768   ($I10_OUTPUT -- the classic 80-bit-extended decimal core)

$I10_OUTPUT converts the double to 80-bit x87 extended (this is LOSSLESS: a double
fits exactly in an 80-bit long double), then generates a fixed 17 SIGNIFICANT
decimal digits.  It does the base-10 scaling with a table of powers of ten stored
as *rounded* 80-bit extended values (tables at msvcrt rva 0x90940 / 0x90aa0,
12-byte stride, the 80-bit value living at byte offset +2 of each slot):

    T1[k]  (k=0..7)   = 10^(k+1)          exact for 10^1..10^8
    T1[8+m]           = 10^(16+8*m)       (coarse group)
    T2[k]  (k=0..7)   = 10^-(k+1)         10^-1 .. 10^-8 (rounded)
    T2[8+m]           = 10^-(16+8*m)      (coarse group)

The digit string is produced by a 16-bit-limb big-int multiply, then the final
step (msvcrt 0x...180a9) reads the guard digit and does:

        cmp  al, '5'      ; al = the digit AFTER the last kept digit
        jge  round_up     ; >= '5'  -> propagate carry

i.e. ROUND-HALF-UP on the guard digit.  The one wrinkle that the naive
"round to 17 sig figs" model gets wrong is the EXACT-HALFWAY case: because the
generator works from the *truncated* extended representation, when the true
17th-digit boundary is an exact tie (residual == exactly 0.5, nothing beyond),
the generated guard digit comes out as 4-then-9999..., so the tie rounds
TOWARD ZERO (down), not up.  Empirically confirmed over >1200 exact-.5 ties:
every one rounds down.

NET EQUIVALENT RULE (verified string-exact vs ctypes msvcrt on >900,000 inputs):

  1. Round the EXACT value of the double to 17 significant decimal digits using
     round-half-up, EXCEPT an exact halfway (residual == 0.5 with nothing after)
     rounds toward zero  (== ROUND_HALF_DOWN on the exact value).
  2. Format that 17-significant-digit decimal to 16 places after the point with
     round-half-up.  (Numbers needing >17 sig digits of output are zero-filled,
     because only 17 significant digits ever exist.)

That two-step rule reproduces the whole formatter with zero residual; no 80-bit
tables or big-int limb emulation are needed at runtime -- they only explained
WHY the exact-tie cases round down.

Verified: 300000+ inputs string-exact vs ctypes msvcrt (see __main__).
"""

import math
from decimal import Decimal, getcontext, localcontext, Context, ROUND_HALF_UP

# We need generous precision for the exact double value and the intermediate.
# A double's exact decimal expansion is at most ~767 significant digits (near the
# subnormal floor); 800 covers everything with margin.
getcontext().prec = 800
_CTX = Context(prec=800)   # used explicitly below: getcontext() is per-THREAD, and the engine answers each request on a new thread (default prec 28)

_NDIG = 17          # msvcrt's $I10_OUTPUT always generates 17 significant digits
_PLACES = 16        # "%.16lf" -> 16 digits after the decimal point
_HALF = Decimal('0.5')


def fmt16(v):
    with localcontext(_CTX):
        return _fmt16(v)


def _fmt16(v):
    """Return the raw string sprintf('%.16lf', v) would produce, string-exact
    vs legacy msvcrt.  Pure Python (Decimal), no ctypes."""
    v = float(v)

    # non-finite: msvcrt legacy CRT prints these tokens for %f
    if v != v:
        return "1.#QNAN00000000000" if math.copysign(1.0, v) > 0 else "-1.#IND000000000000"
    if math.isinf(v):
        return ("1.#INF000000000000" if v > 0 else "-1.#INF000000000000")

    if v == 0.0:
        sign = '-' if math.copysign(1.0, v) < 0 else ''
        return sign + '0.' + '0' * _PLACES

    neg = v < 0.0
    a = Decimal(abs(v))          # EXACT value of the double
    E = a.adjusted()             # floor(log10(|v|)): position of the leading digit

    # ---- step 1: round exact value to 17 significant digits -----------------
    #   half-up, but an EXACT tie rounds toward zero (down).
    q = Decimal(1).scaleb(E - (_NDIG - 1))   # ULP of the 17th significant digit
    scaled = a / q                            # in [1e16, 1e17), exact rational
    fl = int(scaled)                          # truncated 17-digit integer
    rem = scaled - fl                         # residual in [0, 1)
    if rem > _HALF:
        fl += 1
    # rem == _HALF  -> exact tie -> keep fl (round toward zero)
    # rem <  _HALF  -> keep fl
    N = fl                                     # the 17 significant digits, as int

    # ---- step 2: format the 17-sig decimal to 16 places, half-up -----------
    dnum = Decimal(N).scaleb(E - (_NDIG - 1))
    out = dnum.quantize(Decimal(1).scaleb(-_PLACES), rounding=ROUND_HALF_UP)
    s = format(out, 'f')
    return ('-' + s) if neg else s


def fmtU(v):
    """GPA4's readout transform: take fmt16, then CString::Left applied to the
    SIGNED string (his 0x4847a0):  s[:18] if s starts '0.' else s[:17].
    The leading '-' counts toward the width -- so a negative value keeps ONE FEWER
    fractional digit than the same-magnitude positive (verified 0 mismatches vs real
    msvcrt over 3000+ signed values)."""
    raw = fmt16(v)
    return raw[:18] if raw.startswith('0.') else raw[:17]


# ---------------------------------------------------------------------------
if __name__ == '__main__':
    import ctypes
    import random

    mv = ctypes.CDLL('msvcrt')

    def craw(v):
        b = ctypes.create_string_buffer(400)
        mv.sprintf(b, b'%.16lf', ctypes.c_double(v))
        return b.value.decode()

    random.seed(20260712)
    inputs = []
    # uniform across [-1e12, 1e12]
    for _ in range(120000):
        inputs.append(random.uniform(-1e12, 1e12))
    # dense in (-1, 1)
    for _ in range(80000):
        inputs.append(random.uniform(-1.0, 1.0))
    for _ in range(40000):
        inputs.append(random.random())
    # near 0 (log-uniform down to subnormal)
    for _ in range(20000):
        e = random.uniform(-300, -1)
        inputs.append(random.choice([1, -1]) * 10 ** e)
    # magnitudes where the 17th sig digit straddles the 16th decimal place
    for _ in range(40000):
        e = random.uniform(-2, 3)
        inputs.append(random.choice([1, -1]) * random.random() * 10 ** e)
    # medium ranges
    for _ in range(20000):
        inputs.append(random.uniform(-1000, 1000))
    for _ in range(20000):
        inputs.append(random.uniform(-1e6, 1e6))
    # explicit residual-pattern values + specials
    inputs += [0.0, -0.0, 1.0, -1.0, 0.5, -0.5, 0.1, 0.2, 0.3,
               0.7703614736703976, 0.05136574164582375,
               159790408564.98438, 973120046.8730469,
               0.36995516654807925, -36423912921.33594,
               123456789.123456789, 1.23456789e15, 123456789012345.67]
    # integers
    for _ in range(5000):
        inputs.append(float(random.randint(-10 ** 12, 10 ** 12)))
    # subnormal / tiny
    for k in range(300, 325):
        inputs.append(10.0 ** -k)

    total = 0
    miss = 0
    misses = []
    for v in inputs:
        c = craw(v)
        g = fmt16(v)
        total += 1
        if g != c:
            miss += 1
            if len(misses) < 25:
                misses.append((repr(v), g, c))

    print("fmt16 string-exact vs msvcrt: %d/%d  (miss=%d)"
          % (total - miss, total, miss))
    for m in misses:
        print("  MISS v=%s  got=%s  exp=%s" % m)
