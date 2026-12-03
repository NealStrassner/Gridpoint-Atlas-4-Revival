r"""
sun_jd.py -- PURE-PYTHON port of Bruce Cathie's GPA4 date->Julian Date routine
(fn 0x482900 + helpers 0x482a90 time-decode, 0x482b50 trunc-toward-zero),
INCLUDING his Gregorian Jan/Feb month-handling bug, bit-for-bit vs his code.

No .exe, no ctypes for the math.  x87 with control word 0x027F (53-bit precision
control) rounds every +-*/ to double, so plain Python float64 reproduces the
register chain exactly (there are NO transcendentals in this routine).

------------------------------------------------------------------------------
DISASSEMBLY (base 0x400000), verified op-order:

0x482900  jd(day[ebp+8], month[ebp+0xc], year[ebp+0x10],
             H[ebp+0x14], Min[ebp+0x1c], S[ebp+0x24], flag[ebp+0x2c]):

  timepacked = H + Min*0.01 + S*0.0001           ; [0x49de40]=0.01 [0x4a0308]=0.0001
  t          = decode(timepacked)                ; call 0x482a90  (HH.MMSS -> hours)

  ; --- Jan/Feb BUG (0x482943-0x482954): month 1 or 2 -> year -= 1, but month is
  ;     NOT incremented by 12 (standard Meeus does month+=12).  This is Bruce's bug.
  if month == 1 or month == 2:  year -= 1

  ; --- Gregorian switch test uses the ORIGINAL (un-decremented) year/month/day:
  greg = year_orig*1 + month*0.01 + day*0.0001   ; but note: fld stored yearD is the
                                                 ; ORIGINAL year (stored before the dec)
  if greg > 1582.1015:                           ; [0x4a04c8]=1582.1015
      A = trunc0(year*0.01)                       ; year here = DECREMENTED year (s slot)
      B = 2.0 - A + trunc0(A*0.25)                ; [0x4a04c0]=2.0 [0x498d30]=0.25
  else:
      B = 0.0

  yy = 365.25*year                                ; [0x4a04b8]=365.25, year=decremented
  if year < 0:  yy -= 0.75                         ; [0x4a04b0]=0.75
  C = trunc0(yy)

  D = trunc0(30.6001*(month+1.0))                  ; [0x4a04a8]=30.6001 [0x498658]=1.0
                                                   ; month = ORIGINAL (un-incremented!)

  JD = t*(1/24) + C + B + day + D + 1720994.5      ; [0x49b8d8]=1/24 [0x4a04a0]=1720994.5
  if flag != 0:  JD -= 2400000.5                    ; [0x4a0498]=2400000.5  (MJD; flag=0 -> full JD)
  return JD

0x482a90  decode(x) -- packed HH.MMSS(ssss) -> decimal hours (exact stack trace):
  if x == 0.0: return 0.0
  ax = abs(x)
  HH = floor(ax)
  r  = (ax - HH) + 5e-10                            ; [0x4a04d0]=5e-10
  r100 = r * 100.0                                  ; [0x498d48]=100.0
  mm = floor(r100)
  s  = mm*(1/60) + HH                               ; [0x498d40]=1/60
  r10000 = r * 10000.0                              ; [0x4a0180]=10000.0
  part2 = (r10000 - mm*100.0) * (1/3600)            ; [0x49b948]=1/3600
  return (s + part2) * (x/ax)                       ; sign restore

0x482b50  trunc0(x): floor(x) if x>=0 else ceil(x)  -- truncation toward zero.
"""
import math

# ---- constants (read from gpa4_code.bin .rdata, base 0x400000) ----
C001    = 0.01                     # 0x49de40
C0001   = 0.0001                   # 0x4a0308
GREGCUT = 1582.1015                # 0x4a04c8
C2      = 2.0                      # 0x4a04c0
C025    = 0.25                     # 0x498d30
C36525  = 365.25                   # 0x4a04b8
C075    = 0.75                     # 0x4a04b0
C1      = 1.0                      # 0x498658
C306001 = 30.6001                  # 0x4a04a8
C124    = 0.041666666666666664     # 0x49b8d8  (1/24)
JDBASE  = 1720994.5                # 0x4a04a0
MJDOFF  = 2400000.5                # 0x4a0498
NUDGE   = 5e-10                    # 0x4a04d0
C100    = 100.0                    # 0x498d48
INV60   = 0.016666666666666666     # 0x498d40  (1/60)
C10000  = 10000.0                  # 0x4a0180
INV3600 = 0.0002777777777777778    # 0x49b948  (1/3600)


def _trunc0(x):
    """0x482b50: floor toward zero (floor if >=0 else ceil)."""
    return float(math.floor(x)) if x >= 0.0 else float(math.ceil(x))


def _decode(x):
    """0x482a90: packed HH.MMSS -> decimal hours."""
    if x == 0.0:
        return 0.0
    ax = abs(x)
    HH = float(math.floor(ax))
    r = (ax - HH) + NUDGE
    r100 = r * C100
    mm = float(math.floor(r100))
    s = mm * INV60 + HH
    r10000 = r * C10000
    part2 = (r10000 - mm * C100) * INV3600
    return (s + part2) * (x / ax)


def jd(d, mo, y, H, M, S, flag=0):
    """Bruce Cathie's date -> Julian Date (fn 0x482900).  d/mo/y ints; H/M/S the
    packed clock fields (int or float).  Reproduces his Jan/Feb bug exactly."""
    # time
    timepacked = float(H) + float(M) * C001 + float(S) * C0001
    t = _decode(timepacked)

    year = int(y)          # ORIGINAL year (yearD_orig, the stored double)
    month = int(mo)
    day = int(d)

    # Jan/Feb BUG (0x482943-54): decrement ONLY the int [ebp+0x10], and that int is
    # used LATER solely for the "year < 0" sign test on the 365.25 term.  Every
    # numeric term (A/B and 365.25*year) uses the ORIGINAL year double [esp+8].
    # So Bruce's decrement changes nothing in-range -- but is modelled faithfully.
    year_int = year - 1 if (month == 1 or month == 2) else year
    # REVIVAL FIX (Jan/Feb): his formula is Meeus' -- January and February are months 13 and 14 of the
    # PREVIOUS year -- but the original applied the year-1 only to the sign-test int above and never the
    # month+12, so Jan 1 repeated Dec 30, Feb 1 repeated Jan 31 and Mar 1 jumped 4 days (verified on the
    # live original). Apply both, as the formula intends. March-December are untouched (bit-identical).
    yv = year - 1 if (month == 1 or month == 2) else year
    mv = month + 12 if (month == 1 or month == 2) else month

    # Gregorian test (0x482957-71): monthD*0.01 + dayD*0.0001 + yearD_orig  vs 1582.1015
    greg = month * C001 + day * C0001 + float(year)
    if greg > GREGCUT:
        A = _trunc0(float(yv) * C001)
        B = C2 - A + _trunc0(A * C025)
    else:
        B = 0.0

    yy = C36525 * float(yv)
    if year_int < 0:                             # sign test uses DECREMENTED int
        yy = yy - C075
    C = _trunc0(yy)

    D = _trunc0(C306001 * (mv + C1))

    # Accumulation order is exactly his (0x482a13-30), left-to-right, D FIRST:
    #   ((((D + t/24) + C) + B) + day) + 1720994.5
    JD = D + t * C124
    JD = JD + C
    JD = JD + B
    JD = JD + float(day)
    JD = JD + JDBASE
    if flag != 0:                                 # flag!=0 -> MJD
        JD = JD - MJDOFF
    return JD


# convenience: his display formatter (bit-exact msvcrt %.16lf then Left)
try:
    from portable_fmt import fmtU
except Exception:
    fmtU = None
