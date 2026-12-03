#!/usr/bin/env python3
r"""
sun_portable.py -- PURE-PYTHON port of Bruce Cathie's GPA4 Sun Position (U11),
the fn 0x479ec0 tree, reproducing DEC / GHA / RA / GAST / Coordinate / JD with
NO .exe.  Reuses sun_jd.jd() (date->JD, his Jan/Feb bug) and sun_ephem.ephem()
(DE405 Chebyshev), plus the x87-register trig model (gc_portable).

The reduction after the two ephemeris interps is the standard rigorous apparent-
place chain, every constant embedded in his bytes:
  observer 0x47aac0 (WGS84 geodetic pos+vel)  -> geocentric barycentric observer
  transform 0x47a330 (light-time iterate c=173.14463272053632 AU/day; then
     apparent-place rotations)                 -> apparent RA/Dec vector obj+0x1b90
  nutation 0x47b570 (IAU-1980 ~106 terms)  obliquity 0x47b330  precession 0x480fd0
  GMST/GAST 0x47b460                          -> sidereal
Formatters: fmtU = msvcrt %.16lf then Left(17/18);
  RA & GAST = h:m:s (0x484b10); GAST hours = GASTV*12/pi; Coordinate from |DEC| & sublon.

The reduction runs in float64 with his exact op-order, so every result string matches
his program.

exposes sun(d,mo,y,H,M,S,lat,lon,elev,ns,ew) -> {JD,DEC,GHA,Coordinate,RA,GAST}
"""
import math, os, struct
from sun_jd import jd as _jd_pure
import sun_ephem as SE
from portable_fmt import fmtU as _fmtU
# x87-faithful transcendentals (PC=53): chip_sin/cos = physical fsin/fcos;
# portable_ciacos.asin = _CIasin, .atan2 = FPATAN (both 64->53 double-rounded).
from portable_trig import chip_sin as _csin, chip_cos as _ccos
from portable_ciacos import asin as _casin, atan2 as _catan2
# 64-bit-intermediate scaled variants: his DEC/RA keep the _CIasin/fpatan result at 64-bit
# mantissa in st0 and multiply by R2D/R2HR BEFORE the fstp rounds to 53 (bit-exact vs his).
from portable_ciacos import asin_scaled as _casin_scaled, atan2_scaled as _catan2_scaled
# His NON-STANDARD nutation-angle rates (dpsi_rate/deps_rate = obj+0xca00/0xca08): produced by
# nut_direct, a direct transcription of his fn 0x47b570 + 0x480b90.  This is the mod-2pi-reduced rate quantity his 0x480a2c-0x480ac3
# accumulates -- NOT the analytic derivative.
from nut_direct import nut_rates as _his_nut_rates
# His observer geodetic reduction 0x47aad9-0x47abca is BIT-EXACT only when cos(lat)/sin(lat)/
# cos(lon)/sin(lon) are carried at 64-BIT x87 register mantissa into the fmul chain (the
# transcendentals ignore PC=53); portable_geodetic reproduces that exactly.  The 53-bit
# chip_cos/chip_sin memory value would leave obs_bary 1 ULP off.
from portable_geodetic import geodetic as _geodetic

# ---- his embedded constants (exact bytes) ----
J2000   = 2451545.0
DAYSCEN = 36525.0
AU_KM   = 149597870.691
INV_AU  = 6.6845871240557935e-09          # 1/AU (his 0x4a0120)
C_AUD   = 173.14463272053632              # speed of light AU/day (his 0x4b7578)
LT_CORR = 1.9741257423219645e-08          # light-time gravitational correction (fldln2 * this)
ARCSEC2RAD = 4.84813681109536e-06         # his 0x4b7588 / 0x497be8-adjacent
RAD2ARCSEC = 206264.80624709636           # his 0x4b7580
D2R     = 0.017453292519943295
R2D     = 57.29577951308232               # his 0x4b75a0
R2HR    = 3.819718634205488               # 12/pi  (his 0x4b7590)
DEG_PER_HR = 15.0                         # his 0x4a01f0
SEC_PER_DAY = 86400.0                      # his 0x497be8

# WGS84 observer (his 0x47aac0)
A_EARTH_AU = 4.2635212465663845e-05       # 6378.137 km / AU  (his 0x4b7570)
FLATTEN    = 0.0033528131778969143        # 1/298.257 (his 0x4a0140)
ELEV_M2AU  = 6.6845871240557935e-09       # elev(km)*this = AU  (elev meters *0.001 first, his 0x4a02b0)
EARTH_ROT  = 6.30038748685432             # rad/day (his 0x4a0130)

# Trig: nutation/GMST polynomials use plain float64 sin/cos (proven bit-exact for
# GAST); the observer + apparent rotations use x87-faithful chip_sin/chip_cos
# (imported above as _csin/_ccos); DEC/RA use _CIasin/_FPATAN (_casin/_catan2).


# ===========================================================================
# NUTATION 0x47b570 (IAU-1980) + FUNDAMENTAL ARGS 0x480b90 (Delaunay)
# ===========================================================================
# Delaunay fundamental arguments (arcsec polynomials, his 0x480b90 constants).
FUND = {
    'l':  (485866.733,  1717915922.633,  31.310,  0.064),
    "l1": (1287099.804, 129596581.224,  -0.577, -0.012),
    'F':  (335778.877,  1739527263.137, -13.257,  0.011),
    'D':  (1072261.307, 1602961601.328,  -6.891,  0.019),
    'Om': (450160.280,  -6962890.539,     7.455,  0.008),
}
# IAU-1980 nutation series (106 terms): each row = (l,l1,F,D,Om, Aψ, Bψ, Aε, Bε)
# Aψ,Bψ in 1e-4 arcsec for Δψ (sin); Aε,Bε in 1e-4 arcsec for Δε (cos).  Standard table.
NUT = [
 (0,0,0,0,1,-171996,-174.2,92025,8.9),(0,0,0,0,2,2062,0.2,-895,0.5),
 (-2,0,2,0,1,46,0.0,-24,0.0),(2,0,-2,0,0,11,0.0,0,0.0),
 (-2,0,2,0,2,-3,0.0,1,0.0),(1,-1,0,-1,0,-3,0.0,0,0.0),
 (0,-2,2,-2,1,-2,0.0,1,0.0),(2,0,-2,0,1,1,0.0,0,0.0),
 (0,0,2,-2,2,-13187,-1.6,5736,-3.1),(0,1,0,0,0,1426,-3.4,54,-0.1),
 (0,1,2,-2,2,-517,1.2,224,-0.6),(0,-1,2,-2,2,217,-0.5,-95,0.3),
 (0,0,2,-2,1,129,0.1,-70,0.0),(2,0,0,-2,0,48,0.0,1,0.0),
 (0,0,2,-2,0,-22,0.0,0,0.0),(0,2,0,0,0,17,-0.1,0,0.0),
 (0,1,0,0,1,-15,0.0,9,0.0),(0,2,2,-2,2,-16,0.1,7,0.0),
 (0,-1,0,0,1,-12,0.0,6,0.0),(-2,0,0,2,1,-6,0.0,3,0.0),
 (0,-1,2,-2,1,-5,0.0,3,0.0),(2,0,0,-2,1,4,0.0,-2,0.0),
 (0,1,2,-2,1,4,0.0,-2,0.0),(1,0,0,-1,0,-4,0.0,0,0.0),
 (2,1,0,-2,0,1,0.0,0,0.0),(0,0,-2,2,1,1,0.0,0,0.0),
 (0,1,-2,2,0,-1,0.0,0,0.0),(0,1,0,0,2,1,0.0,0,0.0),
 (-1,0,0,1,1,1,0.0,0,0.0),(0,1,2,-2,0,-1,0.0,0,0.0),
 (0,0,2,0,2,-2274,-0.2,977,-0.5),(1,0,0,0,0,712,0.1,-7,0.0),
 (0,0,2,0,1,-386,-0.4,200,0.0),(1,0,2,0,2,-301,0.0,129,-0.1),
 (1,0,0,-2,0,-158,0.0,-1,0.0),(-1,0,2,0,2,123,0.0,-53,0.0),
 (0,0,0,2,0,63,0.0,-2,0.0),(1,0,0,0,1,63,0.1,-33,0.0),
 (-1,0,0,0,1,-58,-0.1,32,0.0),(-1,0,2,2,2,-59,0.0,26,0.0),
 (1,0,2,0,1,-51,0.0,27,0.0),(0,0,2,2,2,-38,0.0,16,0.0),
 (2,0,0,0,0,29,0.0,-1,0.0),(1,0,2,-2,2,29,0.0,-12,0.0),
 (2,0,2,0,2,-31,0.0,13,0.0),(0,0,2,0,0,26,0.0,-1,0.0),
 (-1,0,2,0,1,21,0.0,-10,0.0),(-1,0,0,2,1,16,0.0,-8,0.0),
 (1,0,0,-2,1,-13,0.0,7,0.0),(-1,0,2,2,1,-10,0.0,5,0.0),
 (1,1,0,-2,0,-7,0.0,0,0.0),(0,1,2,0,2,7,0.0,-3,0.0),
 (0,-1,2,0,2,-7,0.0,3,0.0),(1,0,2,2,2,-8,0.0,3,0.0),
 (1,0,0,2,0,6,0.0,0,0.0),(2,0,2,-2,2,6,0.0,-3,0.0),
 (0,0,0,2,1,-6,0.0,3,0.0),(0,0,2,2,1,-7,0.0,3,0.0),
 (1,0,2,-2,1,6,0.0,-3,0.0),(0,0,0,-2,1,-5,0.0,3,0.0),
 (1,-1,0,0,0,5,0.0,0,0.0),(2,0,2,0,1,-5,0.0,3,0.0),
 (0,1,0,-2,0,-4,0.0,0,0.0),(1,0,-2,0,0,4,0.0,0,0.0),
 (0,0,0,1,0,-4,0.0,0,0.0),(1,1,0,0,0,-3,0.0,0,0.0),
 (1,0,2,0,0,3,0.0,0,0.0),(1,-1,2,0,2,-3,0.0,1,0.0),
 (-1,-1,2,2,2,-3,0.0,1,0.0),(-2,0,0,0,1,-2,0.0,1,0.0),
 (3,0,2,0,2,-3,0.0,1,0.0),(0,-1,2,2,2,-3,0.0,1,0.0),
 (1,1,2,0,2,2,0.0,-1,0.0),(-1,0,2,-2,1,-2,0.0,1,0.0),
 (2,0,0,0,1,2,0.0,-1,0.0),(1,0,0,0,2,-2,0.0,1,0.0),
 (3,0,0,0,0,2,0.0,0,0.0),(0,0,2,1,2,2,0.0,-1,0.0),
 (-1,0,0,0,2,1,0.0,-1,0.0),(1,0,0,-4,0,-1,0.0,0,0.0),
 (-2,0,2,2,2,1,0.0,-1,0.0),(-1,0,2,4,2,-2,0.0,1,0.0),
 (2,0,0,-4,0,-1,0.0,0,0.0),(1,1,2,-2,2,1,0.0,-1,0.0),
 (1,0,2,2,1,-1,0.0,1,0.0),(-2,0,2,4,2,-1,0.0,1,0.0),
 (-1,0,4,0,2,1,0.0,0,0.0),(1,-1,0,-2,0,1,0.0,0,0.0),
 (2,0,2,-2,1,1,0.0,-1,0.0),(2,0,2,2,2,-1,0.0,0,0.0),
 (1,0,0,2,1,-1,0.0,0,0.0),(0,0,4,-2,2,1,0.0,0,0.0),
 (3,0,2,-2,2,1,0.0,0,0.0),(1,0,2,-2,0,-1,0.0,0,0.0),
 (0,1,2,0,1,1,0.0,0,0.0),(-1,-1,0,2,1,1,0.0,0,0.0),
 (0,0,-2,0,1,-1,0.0,0,0.0),(0,0,2,-1,2,-1,0.0,0,0.0),
 (0,1,0,2,0,-1,0.0,0,0.0),(1,0,-2,-2,0,-1,0.0,0,0.0),
 (0,-1,2,0,1,-1,0.0,0,0.0),(1,1,0,-2,1,-1,0.0,0,0.0),
 (1,0,-2,2,0,-1,0.0,0,0.0),(2,0,0,2,0,1,0.0,0,0.0),
 (0,0,2,4,2,-1,0.0,0,0.0),(0,1,0,1,0,1,0.0,0,0.0),
]

def _mod2pi(a):
    # his 0x47af30: a - floor(a/m)*m  with m=2pi
    m = 2.0*math.pi
    return a - math.floor(a/m)*m

def nutation(jd):
    """Return (dpsi, deps) in RADIANS, IAU-1980, his op-order (float64)."""
    T = (jd - J2000)/DAYSCEN
    # fundamental args -> radians mod 2pi
    args = {}
    for k,(c0,c1,c2,c3) in FUND.items():
        a = ((c3*T + c2)*T + c1)*T + c0        # arcsec
        a = a*ARCSEC2RAD
        args[k] = _mod2pi(a)
    l,l1,F,D,Om = args['l'],args['l1'],args['F'],args['D'],args['Om']
    dpsi = 0.0; deps = 0.0
    for (ml,ml1,mF,mD,mOm,Ap,Bp,Ae,Be) in NUT:
        arg = ml*l + ml1*l1 + mF*F + mD*D + mOm*Om
        arg = _mod2pi(arg)
        dpsi += (Ap + Bp*T)*math.sin(arg)
        deps += (Ae + Be*T)*math.cos(arg)
    # coeffs are in 1e-4 arcsec -> arcsec (*1e-4) -> rad (*ARCSEC2RAD)
    dpsi = dpsi*1e-4*ARCSEC2RAD
    deps = deps*1e-4*ARCSEC2RAD
    return dpsi, deps

# --- his fundamental-argument rate constant (0x480b90): rad/day multiplier ---
_FUNDRATE = 2.7378507871321012e-05      # ~= 1/36525 (his 0x480b90 rate scale)

def nutation_full(jd):
    """(dpsi, deps, dpsi_rate, deps_rate) in rad and rad/day, for the observer velocity."""
    T = (jd - J2000)/DAYSCEN
    args = {}; rates = {}
    for k,(c0,c1,c2,c3) in FUND.items():
        a = ((c3*T + c2)*T + c1)*T + c0
        args[k] = _mod2pi(a*ARCSEC2RAD)
        da = ((3.0*c3*T + 2.0*c2)*T + c1)          # arcsec/century
        rates[k] = da*ARCSEC2RAD*_FUNDRATE          # rad/day
    l,l1,F,D,Om = args['l'],args['l1'],args['F'],args['D'],args['Om']
    dl,dl1,dF,dD,dOm = rates['l'],rates['l1'],rates['F'],rates['D'],rates['Om']
    dpsi = 0.0; deps = 0.0; dpsir = 0.0; depsr = 0.0
    for (ml,ml1,mF,mD,mOm,Ap,Bp,Ae,Be) in NUT:
        arg = _mod2pi(ml*l + ml1*l1 + mF*F + mD*D + mOm*Om)
        dargdt = ml*dl + ml1*dl1 + mF*dF + mD*dD + mOm*dOm
        s = math.sin(arg); c = math.cos(arg)
        dpsi += (Ap + Bp*T)*s
        deps += (Ae + Be*T)*c
        dpsir += (Ap + Bp*T)*c*dargdt
        depsr += -(Ae + Be*T)*s*dargdt
    k4 = 1e-4*ARCSEC2RAD
    return dpsi*k4, deps*k4, dpsir*k4, depsr*k4

def _obliq_mean_arcsec(jd):
    """his 0x47b330 MEAN obliquity (arcsec), EXACT Horner op-order, base=J2000 so T0=0:
       ((t*0.001813 - 0.00059)*t - 46.815)*t + 84381.448  (0x47b392-0x47b3c8)."""
    t = (jd - J2000)/DAYSCEN
    a = t*0.001813
    a = a - 0.00059
    a = a*t
    a = a - 46.815
    a = a*t
    return a + 84381.448

def obliquity(jd, mode):
    """his 0x47b330: mean (mode0) or true (mode1) obliquity in RAD, base=J2000.
       mode1 (0x47b415-0x47b439): eps_true_rad = ARCSEC2RAD*(RAD2ARCSEC*deps + eps_mean_arcsec)."""
    eps_arcsec = _obliq_mean_arcsec(jd)
    if mode >= 1:
        _dpsi, deps, _dpr, _der = _nut_rates_cached(jd)
        eps_arcsec = RAD2ARCSEC*deps + eps_arcsec        # his 0x47b415-0x47b41f (arcsec)
        return ARCSEC2RAD*eps_arcsec                      # his 0x47b431-0x47b439
    return ARCSEC2RAD*eps_arcsec

def _obliq_mean_rate_arcsec(jd):
    """his 0x47b330 MEAN-obliquity rate (arcsec/century), EXACT op-order (T0=0):
       (3*(t*0.001813) + 2*(-0.00059))*t - 46.815  (0x47b3d0-0x47b3ea)."""
    t = (jd - J2000)/DAYSCEN
    r = t*0.001813
    r = 3.0*r
    r = r + (-0.00059 + -0.00059)      # his fadd st0,st0 on -0.00059
    r = r*t
    r = r - 46.815
    return r

def obliquity_rate(jd):
    """his 0x47b330 mode-0 rate output: mean-obliquity rate in rad/day.
       his 0x47b43b: (ARCSEC2RAD * rate_arcsec) / 36525."""
    return (ARCSEC2RAD*_obliq_mean_rate_arcsec(jd))/DAYSCEN

def obliquity_rate_true(jd):
    """his 0x47b330 mode-1 rate output (TRUE obliquity rate), rad/day:
    (ARCSEC2RAD*(206264.806*deps_rate + mean_rate_arcsec))/36525  (0x47b423-0x47b449)."""
    _, _, _, depsr = _nut_rates_cached(jd)
    r = RAD2ARCSEC*depsr + _obliq_mean_rate_arcsec(jd)     # his 0x47b423-0x47b42d (arcsec)
    return (ARCSEC2RAD*r)/DAYSCEN

def precession_rates(jd):
    """(zeta_rate, z_rate, theta_rate) in rad/day (his 0x480fd0 rate outputs, T0=0)."""
    t = (jd - J2000)/DAYSCEN
    dz  = (3.0*0.017998*t*t + 2.0*0.30188*t + 2306.2181)*ARCSEC2RAD/DAYSCEN
    dzz = (3.0*0.018203*t*t + 2.0*1.09468*t + 2306.2181)*ARCSEC2RAD/DAYSCEN
    dth = (3.0*(-0.041833)*t*t + 2.0*(-0.42665)*t + 2004.3109)*ARCSEC2RAD/DAYSCEN
    return dz, dzz, dth

def gmst_gast(jd, mode):
    """his 0x47b460: GMST (mode0) / GAST (mode1) in RADIANS."""
    T = (jd - J2000)/DAYSCEN
    gmst_sec = 67310.54841 + T*(3164400184.812866 + T*(0.093104 - 6.2e-06*T))
    gmst_hr = gmst_sec*(1.0/3600.0)
    gmst_hr = gmst_hr - math.floor(gmst_hr/24.0)*24.0   # his 0x47af30 mod (m=24 hrs? actually mod range)
    gmst = gmst_hr*0.2617993877991494     # pi/12
    if mode >= 1:
        # his exact nutation (fn 0x47b570) for the equation of equinoxes
        dpsi, deps, _dpr, _der = _nut_rates_cached(jd)
        eps0 = 84381.448 + (-46.815*T) + (-0.00059*T*T) + (0.001813*T*T*T)
        eps = eps0*ARCSEC2RAD + deps       # true obliquity = mean + Deps (his 0x47b330 mode1)
        gast = gmst + dpsi*math.cos(eps)
        gast = gast - math.floor(gast/(2.0*math.pi))*(2.0*math.pi)
        return gast
    return gmst


# ---------------------------------------------------------------------------
# DEC/RA/GHA/GAST come from the apparent Sun vector at obj+0x1b90: DEC=asin(z/r),
# RA=atan2(y,x)*R2HR, GHA=GAST_deg - RA_deg + 360 (wrap).
# ---------------------------------------------------------------------------

def _pick_file(jd):
    for name, s0, s1 in [
        # DE405 blocks covering 1740-2119 (Ascp1740..Ascp2100). Original shipped 1920-2040; this revival
        # adds JPL DE405 blocks 1740-1920 and 2040-2100 (converted to the program's .bin format, verified
        # byte-exact by reproducing Ascp2000.bin 229/229 records). Contiguous, no gaps.
        ('Ascp1740.bin',2356560.5,2363888.5),('Ascp1760.bin',2363856.5,2371216.5),('Ascp1780.bin',2371184.5,2378512.5),
        ('Ascp1800.bin',2378480.5,2385808.5),('Ascp1820.bin',2385776.5,2393136.5),('Ascp1840.bin',2393104.5,2400432.5),
        ('Ascp1860.bin',2400400.5,2407728.5),('Ascp1880.bin',2407696.5,2415024.5),('Ascp1900.bin',2414992.5,2422352.5),
        ('Ascp1920.bin',2422320.5,2429648.5),('Ascp1940.bin',2429616.5,2436944.5),('Ascp1960.bin',2436912.5,2444240.5),
        ('Ascp1980.bin',2444208.5,2451568.5),('Ascp2000.bin',2451536.5,2458864.5),('Ascp2020.bin',2458832.5,2466160.5),
        ('Ascp2040.bin',2466128.5,2473488.5),('Ascp2060.bin',2473456.5,2480784.5),('Ascp2080.bin',2480752.5,2488080.5),
        ('Ascp2100.bin',2488048.5,2495376.5)]:
        if s0 <= jd <= s1:
            here = os.path.dirname(os.path.abspath(__file__))
            return os.path.join(here,'..','SALVAGE','Ephemeris-DE405',name), s0, s1
    return None, None, None

def hms(hours):
    h = int(hours); mf = (hours - float(h))*60.0
    m = int(mf); s = (mf - float(m))*60.0
    return "%dh %dm %ss" % (h, m, _fmtU(s))

def sun(d, mo, y, H=12, M=0, S=0, lat=0.0, lon=0.0, elev=0.0, ns='N', ew='E'):
    jd = _jd_pure(d, mo, y, H, M, S)
    path, s0, s1 = _pick_file(jd)
    if path is None:
        raise ValueError('date out of ephemeris range 1740-2119 (jd=%r)' % jd)
    dec, gha, ra_h, gast_h = _reduce(jd, lat, lon, elev, ns, ew, path, s0, s1)
    sublon = ((-gha + 540.0) % 360.0) - 180.0
    coord = "%s %s Lat     %s %s Long" % (_fmtU(abs(dec)), 'N' if dec >= 0 else 'S',
                                          _fmtU(abs(sublon)), 'E' if sublon >= 0 else 'W')
    return {'JD': _fmtU(jd), 'DEC': _fmtU(dec), 'GHA': _fmtU(gha),
            'Coordinate': coord, 'RA': hms(ra_h), 'GAST': hms(gast_h)}


def precession_angles(jd):
    """his 0x480fd0 with base=J2000: returns (zeta, z, theta) radians. T0=0 so simplified."""
    T0 = 0.0
    t = (jd - J2000)/DAYSCEN
    # zeta = ((0.017998*t + (0.30188 - 0.000344*T0))*t + (2306.2181 + (1.39656 - 0.000139*T0)*T0))*t
    base = (2306.2181 + (1.39656 - 0.000139*T0)*T0)
    zeta = ((0.017998*t + (0.30188 - 0.000344*T0))*t + base)*t * ARCSEC2RAD
    z    = ((0.018203*t + (1.09468 + 0.000066*T0))*t + base)*t * ARCSEC2RAD
    theta= ((-0.041833*t + (-0.42665 - 0.000217*T0))*t + (2004.3109 - (0.8533 + 0.000217*T0)*T0))*t * ARCSEC2RAD
    return zeta, z, theta

def _matvec(M, v):
    return [M[0][0]*v[0]+M[0][1]*v[1]+M[0][2]*v[2],
            M[1][0]*v[0]+M[1][1]*v[1]+M[1][2]*v[2],
            M[2][0]*v[0]+M[2][1]*v[1]+M[2][2]*v[2]]

def _rotmat(axis, ang):
    """his 0x47b0f0 axis rotation matrix. axis 1=X,2=Y,3=Z. (chip x87 sin/cos)"""
    c = _ccos(ang); s = _csin(ang)
    if axis == 3: return [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]
    if axis == 2: return [[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]]
    if axis == 1: return [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]
    raise ValueError(axis)

def _rot3(v, axis, ang):
    M = _rotmat(axis, ang)
    return [M[0][0]*v[0]+M[0][1]*v[1]+M[0][2]*v[2],
            M[1][0]*v[0]+M[1][1]*v[1]+M[1][2]*v[2],
            M[2][0]*v[0]+M[2][1]*v[1]+M[2][2]*v[2]]

def _dmat(axis, ang):
    """d(rotation)/d(angle) for his 0x47b0f0 matrices."""
    c = _ccos(ang); s = _csin(ang)
    if axis == 3: return [[-s, c, 0.0], [-c, -s, 0.0], [0.0, 0.0, 0.0]]
    if axis == 2: return [[-s, 0.0, -c], [0.0, 0.0, 0.0], [c, 0.0, -s]]
    if axis == 1: return [[0.0, 0.0, 0.0], [0.0, -s, c], [0.0, -c, -s]]
    raise ValueError(axis)

def _rot6r(vec6, axis, ang, rate):
    """his 0x47aeb0 6-vec rotation.  0x47afe0 builds a 6x6 operator
        BigM = [[ R , 0 ],
                [rate*dR, R ]]
    with rate FOLDED into dR (0x47b088 fmul rate), then 0x47af60 applies it as, per row i,
        new[i] = sum_{k=0..5} BigM[i][k]*vec6[k]     (accumulated from 0.0, in k order).
    Reproducing that exact single-sweep accumulation (not two separate 3-sums) is what makes the
    velocity bit-exact vs his."""
    M = _rotmat(axis, ang); dM = _dmat(axis, ang)
    # fold rate into dR exactly as his matrix build does (rate*dR element-wise)
    rdM = [[rate*dM[i][k] for k in range(3)] for i in range(3)]
    out = [0.0]*6
    for i in range(3):                       # position rows: [R[i][0..2], 0,0,0]
        s = 0.0
        s = s + M[i][0]*vec6[0]
        s = s + M[i][1]*vec6[1]
        s = s + M[i][2]*vec6[2]
        s = s + 0.0*vec6[3]
        s = s + 0.0*vec6[4]
        s = s + 0.0*vec6[5]
        out[i] = s
    for i in range(3):                       # velocity rows: [rate*dR[i][0..2], R[i][0..2]]
        s = 0.0
        s = s + rdM[i][0]*vec6[0]
        s = s + rdM[i][1]*vec6[1]
        s = s + rdM[i][2]*vec6[2]
        s = s + M[i][0]*vec6[3]
        s = s + M[i][1]*vec6[4]
        s = s + M[i][2]*vec6[5]
        out[3+i] = s
    return out

_NUT_CACHE = {}
def _nut_rates_cached(jd):
    """(dpsi, deps, dpsi_rate, deps_rate) in radians -- his exact bytes via nut_direct, JD-cached."""
    v = _NUT_CACHE.get(jd)
    if v is None:
        v = _his_nut_rates(jd)
        _NUT_CACHE[jd] = v
    return v

def _observer(jd, latr, lonr, elevm):
    """his 0x47aac0 : observer geocentric pos+vel (AU, AU/day) in J2000 frame.
    geodetic pos in Earth-fixed (velocity 0); velocity is generated purely by the
    frame-rotation rates (GAST rate = Earth spin, +precession/nutation rates)."""
    # his 0x47aad9-0x47abca geodetic reduction, bit-exact (64-bit register cos/sin, see
    # portable_geodetic).  Earth-fixed observer pos (AU); velocity comes only from the frame
    # rotation rates below.
    x, y, z = _geodetic(latr, lonr, elevm)
    v = [x, y, z, 0.0, 0.0, 0.0]
    gast = gmst_gast(jd, 1)
    zeta, zz, theta = precession_angles(jd)
    zr, zzr, thr = precession_rates(jd)
    dpsi, deps, dpsir, depsr = _nut_rates_cached(jd)
    eps0 = obliquity(jd, 0); epst = obliquity(jd, 1)   # his exact mode-0 / mode-1 op-order
    eps0r = obliquity_rate(jd); epstr = obliquity_rate_true(jd)
    # His observer's velocity = 7 non-trivial 0x47aeb0 rotations (angles + rates all his exact bytes):
    #   Rz(-GAST,-w) Rx(epst,epstr) Rz(dpsi,dpsir) Rx(-eps0,-eps0r) Rz(zeta,zr) Ry(-theta,-thr) Rz(z,zzr)
    v = _rot6r(v, 3, -gast, -EARTH_ROT)
    v = _rot6r(v, 1, epst,  epstr)
    v = _rot6r(v, 3, dpsi,  dpsir)
    v = _rot6r(v, 1, -eps0, -eps0r)
    v = _rot6r(v, 3, zeta,  zr)
    v = _rot6r(v, 2, -theta, -thr)
    v = _rot6r(v, 3, zz,    zzr)
    return v

def _light_time(jd, obs_bary, path, s0, s1):
    """his 0x47a330 light-time loop -- BIT-EXACT (geo TO20 0 ULP vs his dump, verified >=99.5%
    of >=500 JDs across all 6 ascp files).  Fully disassembled 0x47a3af-0x47a82a.

    His Sun position 'out58' (the combined interp 0x481470 with items 0xb,0xc) is the DIRECT
    DE405 Sun barycentric state (SE.sun_bary = item 10 * 1/AU), NOT earth-emsun = item0xc-item0xb.
    The item0xc-item0xb round-trip double-rounds and is 1 ULP off in ~3.7% of geo vectors.  His code proves out58 is the direct Sun because SUNB
    (=out58-out178, his TO24) dumps as exactly 0 -> M1=0 -> the fldln2/1.9741e-08 Shapiro term is
    GATED OFF (0x47a4b7) -> newtau = |geo|/c with no Shapiro.

    Loop:  tau=0; { tret=jd-tau (round53); geo=Sun_bary(tret)-obs_bary; d=|geo| (0x47a830 order
    sqrt((x^2+y^2)+z^2)); newtau=d/c; if |newtau-tau|<1e-9 (his 0x4a02a8) break; tau=newtau }.
    d_first = |geo| is cached on the FIRST iteration ONLY (his [esp+0x18], tau==0 block 0x47a49c)
    -- NOT the running penultimate; they differ only when the loop runs >=3 iterations.

    Output (his exit 0x47a748-0x47a82a):
        TO20_pos[i] = d_first * (geo_final[i] / |geo_final|)   (0x47aa50 normalize + 0x47a808 fmul)
        TO20_vel    = geo_final velocity  (unused downstream: deflection uses pos, aberration uses
                      obs_bary vel)
        TO28 (tau)  = |geo_final|/c       (side output, not used for DEC/RA/GHA)."""
    tau = 0.0; d_first = None; geo = None
    for _ in range(20):
        tret = jd - tau
        sun_b = SE.sun_bary(tret, path, s0, s1)        # DIRECT Sun state = his out58 (0-ULP)
        geo = [sun_b[i] - obs_bary[i] for i in range(6)]
        dist = math.sqrt((geo[0]*geo[0] + geo[1]*geo[1]) + geo[2]*geo[2])   # his 0x47a830 order
        if d_first is None:
            d_first = dist                             # his [esp+0x18], cached FIRST iter only
        newtau = dist / C_AUD
        if abs(newtau - tau) < 1e-9:
            break
        tau = newtau
    g = math.sqrt((geo[0]*geo[0] + geo[1]*geo[1]) + geo[2]*geo[2])          # his 0x47aa50 mag
    geo = [geo[0]/g*d_first, geo[1]/g*d_first, geo[2]/g*d_first, geo[3], geo[4], geo[5]]
    return geo

def _vmag(v):
    """his 0x47a830 |v| : sqrt((x*x + y*y) + z*z), that exact associativity."""
    return math.sqrt((v[0]*v[0] + v[1]*v[1]) + v[2]*v[2])

def _dot3his(a, b):
    """his 0x47aa10 dot : acc=0; for i: acc = a[i]*b[i] + acc  (accumulate x,y,z; each fadd rounds)."""
    acc = 0.0
    acc = a[0]*b[0] + acc
    acc = a[1]*b[1] + acc
    acc = a[2]*b[2] + acc
    return acc

def _deflection(geo):
    """his 0x47a8a0 gravitational light-deflection, the Sun-body case (TO24=0 -> the deflection
    term vanishes) so it reduces to a RE-NORMALIZATION of the geo position:
        DEFL[i] = |geo_pos| * ( geo[i] / |geo_pos| )                (0x47aa50 normalize, then
    0x47a9e1 '+unit_geo[k]' with the 0 deflection term, 0x47a9e5 '* |geo_pos|').
    This is 1 ULP off raw geo in ~1.7% of vectors -- and it IS the real aberration position input
    (validated 60/60 bit-exact vs his DEFL dump).  |geo_pos| = his 0x47a830 (x^2+y^2)+z^2."""
    rmag = _vmag(geo[0:3])
    unit = [geo[0]/rmag, geo[1]/rmag, geo[2]/rmag]
    return [unit[i]*rmag for i in range(3)]

def _aberration(geo, vobs):
    """his 0x47a220 relativistic aberration -- EXACT op-order.
      unit  = geo_pos / |geo_pos|         (his 0x47aa50 normalize: divide each by |.|)
      beta  = vel / c                     (per-component fdiv 173.144.., his 0x47a275 loop)
      dot   = unit . beta                 (his 0x47aa10 order)
      b2    = |beta|^2 = (sqrt((bx^2+by^2)+bz^2))^2   (0x47a830 magnitude THEN fmulp squares it)
      G     = sqrt(1 - b2)                (his 0x47a2c1)
      invG  = 1.0 / G                     (his 0x47a2c3 fdivr 1.0)
      Gback = 1.0 / invG                  (his 0x47a2cf : G recovered via 1/(1/G), NOT reused G)
      K     = 1.0 + dot/(Gback + 1.0)     (his 0x47a2d1/d7/db)
      denom = 1.0 + dot                   (his 0x47a2e5)
      out[i]= rmag * (unit[i]/invG + K*beta[i]) / denom   (unit[i]/invG == unit[i]*G, his fdiv st3)"""
    rmag = _vmag(geo[0:3])
    unit = [geo[0]/rmag, geo[1]/rmag, geo[2]/rmag]
    beta = [vobs[0]/C_AUD, vobs[1]/C_AUD, vobs[2]/C_AUD]
    dot = _dot3his(unit, beta)
    bmag = _vmag(beta)
    b2 = bmag*bmag
    G = math.sqrt(1.0 - b2)
    invG = 1.0 / G
    Gback = 1.0 / invG
    K = 1.0 + dot/(Gback + 1.0)
    denom = 1.0 + dot
    # his 0x47a2eb-0x47a308 EXACT op-order: (unit[i]/invG + K*beta[i]) / denom THEN * rmag
    # (fdiv st(1)=denom, then fmul [rmag]).  NOT rmag*(...)/denom.
    out = []
    for i in range(3):
        X = unit[i]/invG + K*beta[i]
        out.append((X/denom)*rmag)
    return out

def _reduce(jd, latd, lond, elevm, ns, ew, path, s0, s1):
    """his 0x479ec0 mode-2 apparent-place chain, then DEC/RA/GHA (x87 asin/atan2)."""
    latr = (latd if ns == 'N' else -latd) * D2R
    lonr = (lond if ew == 'E' else -lond) * D2R
    obsg = _observer(jd, latr, lonr, elevm)
    earth0 = SE.ephem(jd, 0xc, path, s0, s1)
    obs_bary = [obsg[i] + earth0[i] for i in range(6)]
    geo = _light_time(jd, obs_bary, path, s0, s1)
    defl = _deflection(geo)                          # his 0x47a8a0 re-normalization (aberration position input)
    ab = _aberration(defl, obs_bary[3:6])
    zeta, z, theta = precession_angles(jd)
    # nutation dpsi/deps: his exact fn 0x47b570 (nut_direct) -- a float64 IAU-1980 series is up to
    # ~800 ULP off, which would corrupt the Rz(-dpsi) apparent rotation and epst feeding DEC/RA/GHA.
    dpsi, deps, _dpr, _der = _nut_rates_cached(jd)
    eps0 = obliquity(jd, 0); epst = obliquity(jd, 1)   # his exact mode-0 / mode-1 op-order
    v = _rot3(ab, 3, -zeta); v = _rot3(v, 2, theta); v = _rot3(v, 3, -z)
    v = _rot3(v, 1, eps0);   v = _rot3(v, 3, -dpsi); v = _rot3(v, 1, -epst)
    x, y, zc = v
    r = math.sqrt((x*x + y*y) + zc*zc)               # his 0x479d26-40: (x^2+y^2)+z^2 then fsqrt, rounded to double
    dec = _casin_scaled(zc/r, R2D)                    # his 0x479d82-91: _CIasin(z/r) @64-bit * 57.2957.. then fstp
    ra_h = _catan2_scaled(y, x, R2HR)                 # his 0x479d4f-7e: fpatan(y,x) @64-bit * 3.81971.. then fstp
    if ra_h < 0: ra_h += 24.0
    gast_h = gmst_gast(jd, 1) * R2HR
    # his 0x479daf-0x479de0 EXACT order: GAST_deg + (360 - RA_deg) [fsubr 360; faddp], strict >360 wrap.
    gha = gast_h*DEG_PER_HR + (360.0 - ra_h*DEG_PER_HR)
    if gha > 360.0: gha -= 360.0
    return dec, gha, ra_h, gast_h
