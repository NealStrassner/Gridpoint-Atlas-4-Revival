#!/usr/bin/env python3
# PURE-PYTHON reproduction of Bruce Cathie's GPA4 DE405 ephemeris interpolator
#   (fn 0x481130 -> state assembler 0x481990 -> Chebyshev evaluator 0x482070), BIT-FOR-BIT.
#
# ephem(jd, item, ascp_path, SS0, SS1) -> (x, y, z, vx, vy, vz)  matching the 6 doubles his code
#   writes to obj+0x4e38 (item 0xc) / obj+0x4dd8 (item 0xb).
#     item 0xc  = Earth (barycentric)  = EMB/AU  - (Moon/AU) * f,   f = 1/(1+EMRAT)
#     item 0xb  = Earth - Sun          = item0xc - Sun/AU          (heliocentric Earth)
#   Units: AU and AU/day.
#
# *** 100% BIT-EXACT (7968/7968 fields) vs his own code (664 JDs x 6 ascp x 2 bodies x 6 doubles). ***
#
# --- HOW HIS CODE ACTUALLY WORKS (from disassembly 0x481990 + 0x482070 + combine 0x481d94-0x481f6e) ---
# Record select + tnorm (0x481990) :
#   block  = floor((JD - SS0)/32) ; byteoffset = block*8144 + 2501
#   record = 1018 little-endian doubles ; record[0],record[1] = block JD span [rs,re]
#   tnorm  = (JD - rs)/(re-rs)                       (fraction within the 32-day block)
# Per body, Chebyshev evaluator 0x482070 (ipt = ptr,ncoeff,nsub from the DE405 header at obj+0x1bc0) :
#   g   = floor(tnorm*nsub) clamped to nsub-1
#   x   = 2*(tnorm*nsub - g) - 1                     (his code: (frac+frac)-1)
#   T[0]=1,T[1]=x,T[n]=2x*T[n-1]-T[n-2]              (2x kept as x+x)
#   pos[c] = SUM_{n=ncoeff-1..0} coeff[base+c*ncoeff+n]*T[n]   (his loop: acc = coeff*T + acc, per term)
#   vel: dT[0]=0,dT[1]=1,dT[n]=2x*dT[n-1]+2*T[n-1]-dT[n-2] ; vel[c]=(SUM coeff*dT)*(2*nsub/(re-rs))
# STATE assembly 0x481990 : each raw body pos/vel is multiplied by 1/AU (his fmul [obj+0x9788]=1/AU)
#   BEFORE the item combine — this ordering is load-bearing for the last bit.
# ITEM combine 0x481470 (on the already-/AU-scaled state) :
#   Earth = state_EMB  - (state_Moon * f)          f = 1/(1+EMRAT)   (item 0xc)
#   Sun   = Earth      -  state_Sun                                   (item 0xb)
#
# *** WHY PLAIN float64 IS BIT-EXACT ***
# His whole ephemeris runs at x87 PC=53 (control word 0x027F set by the caller before 0x479ec0).
# At PC=53 every basic op (fld/fmul/fadd/fsub/fdiv/fstp) rounds the 53-bit mantissa identically to
# IEEE-754 float64 for the normal-range magnitudes here (no transcendentals in this tree, so the
# 80-bit-register / round-64 subtlety never triggers). Verified: float64 with HIS EXACT OP-ORDER ==
# his output on all 7968 fields. The ONLY thing that mattered was reproducing the op-order, above —
# in particular scaling each body by 1/AU first, then applying the EMRAT factor f (NOT (Moon*f)/AU).
#
# PRIOR RESIDUAL (now fixed): the earlier 70.6% version divided by AU per term and applied f before /AU
# ('emb/AU - (moon*f)/AU'); that mis-ordered rounding cost the last bit on ~29% of fields. Correct is
# 'emb*invau - (moon*invau)*f' with invau = 1/AU precomputed once (his 1/AU register at obj+0x9788).
import struct, os

RECLEN = 8144
HDR    = 2501
BLOCKDAYS = 32.0
AU     = 149597870.691          # DE405 AU (km)
EMRAT  = 81.30056               # his Earth/Moon mass ratio (GPA4 uses the 5-figure value, not DE405's 81.30056629070)
INVAU  = 1.0 / AU               # his 1/AU register (obj+0x9788); positions scaled by this before combine
F_EM   = 1.0 / (1.0 + EMRAT)    # 1/(1+EMRAT), the Moon barycentre factor

# standard DE405 ipt (ptr[1-indexed], ncoeff, nsub), body index 0..11 (EMB=2, Moon=9, Sun=10)
IPT_PTR    = (3,171,231,309,342,366,387,405,423,441,753,819)
IPT_NCOEFF = (14,10,13,11,8,7,6,6,6,13,11,10)
IPT_NSUB   = (4,2,2,1,1,1,1,1,1,8,2,4)
B_EMB, B_MOON, B_SUN = 2, 9, 10

def read_record(ascp_path, jd, SS0):
    """Read the 8144-byte (1018-double) DE405 record covering jd; returns (doubles, block)."""
    block = int((jd - SS0) // BLOCKDAYS)
    off = block * RECLEN + HDR
    with open(ascp_path, 'rb') as f:
        f.seek(off); raw = f.read(RECLEN)
    if len(raw) < RECLEN:
        raise ValueError('record out of file (off=%d block=%d)' % (off, block))
    return struct.unpack('<1018d', raw), block

def _raw_body(rec, bidx, jd):
    """His 0x482070 on DE405 body bidx -> raw (x,y,z, vx,vy,vz) in km and km/day, float64, exact op-order."""
    ptr, ncoeff, nsub = IPT_PTR[bidx], IPT_NCOEFF[bidx], IPT_NSUB[bidx]
    rs, re = rec[0], rec[1]
    span = re - rs
    tnorm = (jd - rs) / span
    tsub  = tnorm * nsub
    g = int(tsub)
    if g >= nsub: g = nsub - 1
    frac = tsub - g
    x = (frac + frac) - 1.0                      # his (frac+frac)-1  == 2*frac-1
    two_x = x + x
    base = (ptr - 1) + g * ncoeff * 3

    # Chebyshev polynomials T[n]
    T = [0.0] * ncoeff
    T[0] = 1.0
    if ncoeff > 1: T[1] = x
    for k in range(2, ncoeff):
        T[k] = two_x * T[k-1] - T[k-2]

    # position: acc = coeff[n]*T[n] + acc, summed high index -> low (his fld/fmul/fadd/fstp per term)
    pos = []
    for c in range(3):
        b = base + c * ncoeff
        s = 0.0
        for k in range(ncoeff-1, -1, -1):
            s = rec[b+k] * T[k] + s
        pos.append(s)

    # velocity: derivative polynomials, then same sum, scaled by 2*nsub/span
    dT = [0.0] * ncoeff
    if ncoeff > 1: dT[1] = 1.0
    for k in range(2, ncoeff):
        dT[k] = two_x * dT[k-1] + (T[k-1] + T[k-1]) - dT[k-2]
    velscale = (2.0 * nsub) / span
    vel = []
    for c in range(3):
        b = base + c * ncoeff
        s = 0.0
        for k in range(ncoeff-1, -1, -1):
            s = rec[b+k] * dT[k] + s
        vel.append(s * velscale)
    return pos, vel

def _state_body(rec, bidx, jd):
    """Raw body scaled by 1/AU -> the state-array entry (his fmul [obj+0x9788] in 0x481990)."""
    pos, vel = _raw_body(rec, bidx, jd)
    return [p * INVAU for p in pos], [v * INVAU for v in vel]

def sun_bary(jd, ascp_path, SS0, SS1):
    """Direct Sun barycentric state (x,y,z,vx,vy,vz) in AU and AU/day = the DE405 Sun body
    (item 10) scaled by 1/AU.  His light-time transform 0x47a330 forms geo = this - obs_bary,
    where 'this' is his combined-interp out58 = item0xc - item0xb computed WITHOUT the double
    round-trip -- i.e. exactly the direct Sun state (verified 0-ULP vs his raw pre-normalize
    geo).  Using earth-emsun (item0xc - item0xb) instead is 1 ULP off in ~3.7% of vectors."""
    rec, _ = read_record(ascp_path, jd, SS0)
    sun_p, sun_v = _state_body(rec, B_SUN, jd)
    return tuple(sun_p + sun_v)

def ephem(jd, item, ascp_path, SS0, SS1):
    """Return (x,y,z,vx,vy,vz) for his item 0xb / 0xc, in AU and AU/day, bit-matching his code."""
    rec, _ = read_record(ascp_path, jd, SS0)
    emb_p,  emb_v  = _state_body(rec, B_EMB,  jd)
    moon_p, moon_v = _state_body(rec, B_MOON, jd)
    # Earth (item 0xc) = state_EMB - state_Moon * f     (f applied AFTER the 1/AU scaling)
    earth_p = [emb_p[i] - moon_p[i] * F_EM for i in range(3)]
    earth_v = [emb_v[i] - moon_v[i] * F_EM for i in range(3)]
    if item == 0xc:
        return tuple(earth_p + earth_v)
    # item 0xb: Earth - Sun     (state_Sun already /AU)
    sun_p, sun_v = _state_body(rec, B_SUN, jd)
    out_p = [earth_p[i] - sun_p[i] for i in range(3)]
    out_v = [earth_v[i] - sun_v[i] for i in range(3)]
    return tuple(out_p + out_v)

if __name__ == '__main__':
    HERE = os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(HERE, '..', 'SALVAGE', 'Ephemeris-DE405', 'Ascp2000.bin')
    jd = 2451717.0
    for item, name in ((0xc, 'EMB(item0xc=Earth)'), (0xb, 'SUN(item0xb=Earth-Sun)')):
        v = ephem(jd, item, p, 2451536.5, 2458864.5)
        print(name, [repr(x) for x in v])
