"""
u-blox raw measurement reader: UBX-RXM-RAWX (pseudoranges, Doppler) and UBX-RXM-SFRBX (navigation
messages -> broadcast ephemerides + GPS Klobuchar ionosphere parameters), for every GNSS on the L1 band:

    system    RAWX signal used          navigation message decoded
    GPS  (G)  L1 C/A                    LNAV subframes 1-3 (+ 4 page 18: Klobuchar)
    QZSS (J)  L1 C/A                    LNAV (same layout as GPS)
    Galileo(E) E1 (E1C pilot, else E1B) I/NAV word types 1-5 (from E1B or E5b I pages)
    BeiDou (C) B1I                      D1 subframes 1-3 (MEO/IGSO), D2 subframe 1 pages 1-10 (GEO)
    GLONASS(R) L1 OF                    strings 1-4

    from ubx_raw import read_raw, sat_name
    obs, nav, ion = read_raw("dataGPS/gps1_COM23.ubx")

Satellites are numbered sat = 100 * gnssId + svId with the u-blox gnssId (GPS 0, Galileo 2, BeiDou 3,
QZSS 5, GLONASS 6), so a GPS satellite keeps its PRN as number. Bit layouts follow RTKLIB (rcvraw.c:
decode_subfrm1..4, decode_gal_inav, decode_bds_d1/d2, decode_glostr; ublox.c for the SFRBX framing).
"""
import os
import struct

import numpy as np

from ubx_pvt import iter_ubx

P2 = lambda n: 2.0 ** n  # noqa: E731
SC2RAD = np.pi
C = 299792458.0

GPS, SBAS, GAL, BDS, QZS, GLO = 0, 1, 2, 3, 5, 6
SYS_LETTER = {GPS: "G", SBAS: "S", GAL: "E", BDS: "C", QZS: "J", GLO: "R"}
LETTER_SYS = {v: k for k, v in SYS_LETTER.items()}
FREQ_L1, FREQ_B1I = 1575.42e6, 1561.098e6
GLO_F0, GLO_DF = 1602.0e6, 0.5625e6
# RAWX sigId per system that is kept (preference order: first present per satellite and epoch wins)
SIGNALS = {GPS: (0,), QZS: (0,), GAL: (0, 1), BDS: (0, 1), GLO: (0,)}


def sat_name(sat):
    sat = int(sat)
    return f"{SYS_LETTER.get(sat // 100, '?')}{sat % 100:02d}"


def bds_geo(sat):
    """BeiDou GEO satellites (D2 navigation message, special orbit transformation)."""
    sat = np.asarray(sat)
    prn = sat % 100
    return (sat // 100 == BDS) & ((prn <= 5) | (prn >= 59))


# ----------------------------------------------------------------------------- bit helpers
def _getbitu(buf, pos, ln):
    v = 0
    for i in range(pos, pos + ln):
        v = (v << 1) | ((buf[i // 8] >> (7 - i % 8)) & 1)
    return v


def _getbits(buf, pos, ln):
    v = _getbitu(buf, pos, ln)
    return v - (1 << ln) if v & (1 << (ln - 1)) else v


def _getbitu2(b, p1, l1, p2, l2):
    return (_getbitu(b, p1, l1) << l2) + _getbitu(b, p2, l2)


def _getbits2(b, p1, l1, p2, l2):
    v = _getbitu2(b, p1, l1, p2, l2)
    n = l1 + l2
    return v - (1 << n) if v & (1 << (n - 1)) else v


def _getbitu3(b, p1, l1, p2, l2, p3, l3):
    return (_getbitu2(b, p1, l1, p2, l2) << l3) + _getbitu(b, p3, l3)


def _getbits3(b, p1, l1, p2, l2, p3, l3):
    v = _getbitu3(b, p1, l1, p2, l2, p3, l3)
    n = l1 + l2 + l3
    return v - (1 << n) if v & (1 << (n - 1)) else v


def _getbitg(b, pos, ln):
    """GLONASS sign-magnitude field."""
    v = _getbitu(b, pos + 1, ln - 1)
    return -v if _getbitu(b, pos, 1) else v


def _merge_s(a, b, n):
    """Signed MSB part a and unsigned LSB part (n bits) b."""
    return a * (1 << n) + b


def _crc24q(data):
    crc = 0
    for byte in data:
        crc ^= byte << 16
        for _ in range(8):
            crc <<= 1
            if crc & 0x1000000:
                crc ^= 0x1864CFB
    return crc & 0xFFFFFF


# ----------------------------------------------------------------------------- GPS / QZSS LNAV
def _sf1(b):
    i = 48 + 10 + 2 + 4
    svh = _getbitu(b, i, 6); i += 6
    iodc0 = _getbitu(b, i, 2); i += 2 + 1 + 87
    tgd = _getbits(b, i, 8) * P2(-31); i += 8
    iodc1 = _getbitu(b, i, 8); i += 8
    toc = _getbitu(b, i, 16) * 16.0; i += 16
    f2 = _getbits(b, i, 8) * P2(-55); i += 8
    f1 = _getbits(b, i, 16) * P2(-43); i += 16
    f0 = _getbits(b, i, 22) * P2(-31)
    return dict(week=_getbitu(b, 48, 10), svh=svh, iodc=(iodc0 << 8) | iodc1, tgd=tgd, toc=toc,
                f0=f0, f1=f1, f2=f2)


def _sf2(b):
    i = 48
    d = dict(iode=_getbitu(b, i, 8)); i += 8
    d["crs"] = _getbits(b, i, 16) * P2(-5); i += 16
    d["deln"] = _getbits(b, i, 16) * P2(-43) * SC2RAD; i += 16
    d["M0"] = _getbits(b, i, 32) * P2(-31) * SC2RAD; i += 32
    d["cuc"] = _getbits(b, i, 16) * P2(-29); i += 16
    d["e"] = _getbitu(b, i, 32) * P2(-33); i += 32
    d["cus"] = _getbits(b, i, 16) * P2(-29); i += 16
    d["sqrtA"] = _getbitu(b, i, 32) * P2(-19); i += 32
    d["toe"] = _getbitu(b, i, 16) * 16.0
    return d


def _sf3(b):
    i = 48
    d = dict(cic=_getbits(b, i, 16) * P2(-29)); i += 16
    d["OMG0"] = _getbits(b, i, 32) * P2(-31) * SC2RAD; i += 32
    d["cis"] = _getbits(b, i, 16) * P2(-29); i += 16
    d["i0"] = _getbits(b, i, 32) * P2(-31) * SC2RAD; i += 32
    d["crc"] = _getbits(b, i, 16) * P2(-5); i += 16
    d["omg"] = _getbits(b, i, 32) * P2(-31) * SC2RAD; i += 32
    d["OMGd"] = _getbits(b, i, 24) * P2(-43) * SC2RAD; i += 24
    d["iode3"] = _getbitu(b, i, 8); i += 8
    d["idot"] = _getbits(b, i, 14) * P2(-43) * SC2RAD
    return d


def _sf4_ion(b):
    """Klobuchar alpha/beta from subframe 4 page 18 (SV id 56), else None."""
    if _getbitu(b, 50, 6) != 56:
        return None
    i, sc = 56, [-30, -27, -24, -24, 11, 14, 16, 16]
    out = []
    for e in sc:
        out.append(_getbits(b, i, 8) * P2(e))
        i += 8
    return out


# ----------------------------------------------------------------------------- Galileo I/NAV
def _gal_inav(w):
    """w: {word type: 16-byte word}; types 1-5 needed. Returns eph dict or None."""
    b1, b2, b3, b4, b5 = (w[k] for k in (1, 2, 3, 4, 5))
    iod = [_getbitu(b, 6, 10) for b in (b1, b2, b3, b4)]
    if len(set(iod)) != 1:
        return None
    d = dict(iode=iod[0], iodc=iod[0])
    i = 16
    d["toe"] = _getbitu(b1, i, 14) * 60.0; i += 14
    d["M0"] = _getbits(b1, i, 32) * P2(-31) * SC2RAD; i += 32
    d["e"] = _getbitu(b1, i, 32) * P2(-33); i += 32
    d["sqrtA"] = _getbitu(b1, i, 32) * P2(-19)
    i = 16
    d["OMG0"] = _getbits(b2, i, 32) * P2(-31) * SC2RAD; i += 32
    d["i0"] = _getbits(b2, i, 32) * P2(-31) * SC2RAD; i += 32
    d["omg"] = _getbits(b2, i, 32) * P2(-31) * SC2RAD; i += 32
    d["idot"] = _getbits(b2, i, 14) * P2(-43) * SC2RAD
    i = 16
    d["OMGd"] = _getbits(b3, i, 24) * P2(-43) * SC2RAD; i += 24
    d["deln"] = _getbits(b3, i, 16) * P2(-43) * SC2RAD; i += 16
    d["cuc"] = _getbits(b3, i, 16) * P2(-29); i += 16
    d["cus"] = _getbits(b3, i, 16) * P2(-29); i += 16
    d["crc"] = _getbits(b3, i, 16) * P2(-5); i += 16
    d["crs"] = _getbits(b3, i, 16) * P2(-5)
    i = 16
    svid = _getbitu(b4, i, 6); i += 6
    d["cic"] = _getbits(b4, i, 16) * P2(-29); i += 16
    d["cis"] = _getbits(b4, i, 16) * P2(-29); i += 16
    d["toc"] = _getbitu(b4, i, 14) * 60.0; i += 14
    d["f0"] = _getbits(b4, i, 31) * P2(-34); i += 31
    d["f1"] = _getbits(b4, i, 21) * P2(-46); i += 21
    d["f2"] = _getbits(b4, i, 6) * P2(-59)
    i = 6 + 11 + 11 + 14 + 5                                  # type, ai0, ai1, ai2, region flags
    i += 10                                                   # BGD(E1,E5a): for F/NAV users
    d["tgd"] = _getbits(b5, i, 10) * P2(-32); i += 10         # BGD(E1,E5b): E1 single-frequency, I/NAV
    i += 2                                                    # E5b health
    e1b_hs = _getbitu(b5, i, 2); i += 2 + 1
    e1b_dvs = _getbitu(b5, i, 1)
    d["svh"] = (e1b_hs << 1) | e1b_dvs
    d["week"] = 0
    return d, svid


def _gal_word(p):
    """SFRBX Galileo (8 words: even + odd page) -> (word type, 16-byte word) or None."""
    words = struct.unpack_from("<8I", p, 8)
    v = 0
    for word in words:
        v = (v << 32) | word
    buf = v.to_bytes(32, "big")
    even, odd = buf[:16], buf[16:]
    if _getbitu(even, 0, 1) != 0 or _getbitu(odd, 0, 1) != 1:
        return None
    if _getbitu(even, 1, 1) == 1 or _getbitu(odd, 1, 1) == 1:   # alert page
        return None
    # CRC-24Q over 4 zero bits + even page bits 0..113 + odd page bits 0..81
    bits = (_getbitu(even, 0, 114) << 82) | _getbitu(odd, 0, 82)
    if _crc24q(bits.to_bytes(25, "big")) != _getbitu(odd, 82, 24):
        return None
    wtype = _getbitu(even, 2, 6)
    if wtype > 6:
        return None
    data = (_getbitu(even, 2, 112) << 16) | _getbitu(odd, 2, 16)   # 128-bit word
    return wtype, data.to_bytes(16, "big")


# ----------------------------------------------------------------------------- BeiDou D1 / D2
def _bds_words(p):
    """SFRBX BeiDou (10 x 30-bit words) -> 38-byte buffer (300 bits, MSB first) and the raw words."""
    words = [w & 0x3FFFFFFF for w in struct.unpack_from("<10I", p, 8)]
    v = 0
    for w in words:
        v = (v << 30) | w
    return (v << 4).to_bytes(38, "big"), words


def _bds_d1(s1, s2, s3):
    if _getbitu(s1, 15, 3) != 1 or _getbitu(s2, 15, 3) != 2 or _getbitu(s3, 15, 3) != 3:
        return None
    sow = [_getbitu2(s, 18, 8, 30, 12) for s in (s1, s2, s3)]
    if sow[1] != sow[0] + 6 or sow[2] != sow[1] + 6:
        return None
    d = dict(svh=_getbitu(s1, 42, 1), iodc=_getbitu(s1, 43, 5), week=_getbitu(s1, 60, 13))
    toc = _getbitu2(s1, 73, 9, 90, 8) * 8.0
    d["tgd"] = _getbits(s1, 98, 10) * 0.1e-9                   # TGD1: B1I
    d["f2"] = _getbits(s1, 214, 11) * P2(-66)
    d["f0"] = _getbits2(s1, 225, 7, 240, 17) * P2(-33)
    d["f1"] = _getbits2(s1, 257, 5, 270, 17) * P2(-50)
    d["iode"] = _getbitu(s1, 287, 5)
    d["deln"] = _getbits2(s2, 42, 10, 60, 6) * P2(-43) * SC2RAD
    d["cuc"] = _getbits2(s2, 66, 16, 90, 2) * P2(-31)
    d["M0"] = _getbits2(s2, 92, 20, 120, 12) * P2(-31) * SC2RAD
    d["e"] = _getbitu2(s2, 132, 10, 150, 22) * P2(-33)
    d["cus"] = _getbits(s2, 180, 18) * P2(-31)
    d["crc"] = _getbits2(s2, 198, 4, 210, 14) * P2(-6)
    d["crs"] = _getbits2(s2, 224, 8, 240, 10) * P2(-6)
    d["sqrtA"] = _getbitu2(s2, 250, 12, 270, 20) * P2(-19)
    toe1 = _getbitu(s2, 290, 2)
    toe2 = _getbitu2(s3, 42, 10, 60, 5)
    d["i0"] = _getbits2(s3, 65, 17, 90, 15) * P2(-31) * SC2RAD
    d["cic"] = _getbits2(s3, 105, 7, 120, 11) * P2(-31)
    d["OMGd"] = _getbits2(s3, 131, 11, 150, 13) * P2(-43) * SC2RAD
    d["cis"] = _getbits2(s3, 163, 9, 180, 9) * P2(-31)
    d["idot"] = _getbits2(s3, 189, 13, 210, 1) * P2(-43) * SC2RAD
    d["OMG0"] = _getbits2(s3, 211, 21, 240, 11) * P2(-31) * SC2RAD
    d["omg"] = _getbits2(s3, 251, 11, 270, 21) * P2(-31) * SC2RAD
    d["toe"] = ((toe1 << 15) + toe2) * 8.0
    if toc != d["toe"]:
        return None
    d["toc"] = toc
    return d


def _bds_d2(pg):
    """pg: {page number: 38-byte buffer of subframe 1}, pages 1 and 3-10 needed."""
    if any(_getbitu(pg[k], 42, 4) != k for k in (1, 3, 4, 5, 6, 7, 8, 9, 10)):
        return None
    sow = {k: _getbitu2(pg[k], 18, 8, 30, 12) for k in (1, 3, 4, 5, 6, 7, 8, 9, 10)}
    if sow[3] != sow[1] + 6 or any(sow[k] != sow[k - 1] + 3 for k in range(4, 11)):
        return None
    b = pg[1]
    d = dict(svh=_getbitu(b, 46, 1), iodc=_getbitu(b, 47, 5), week=_getbitu(b, 64, 13))
    toc = _getbitu2(b, 77, 5, 90, 12) * 8.0
    d["tgd"] = _getbits(b, 102, 10) * 0.1e-9
    b = pg[3]
    d["f0"] = _getbits2(b, 100, 12, 120, 12) * P2(-33)
    f1p3 = _getbits(b, 132, 4)
    b = pg[4]
    f1p4 = _getbitu2(b, 46, 6, 60, 12)
    d["f2"] = _getbits2(b, 72, 10, 90, 1) * P2(-66)
    d["iode"] = _getbitu(b, 91, 5)
    d["deln"] = _getbits(b, 96, 16) * P2(-43) * SC2RAD
    cucp4 = _getbits(b, 120, 14)
    b = pg[5]
    cucp5 = _getbitu(b, 46, 4)
    d["M0"] = _getbits3(b, 50, 2, 60, 22, 90, 8) * P2(-31) * SC2RAD
    d["cus"] = _getbits2(b, 98, 14, 120, 4) * P2(-31)
    ep5 = _getbitu(b, 124, 10)
    b = pg[6]
    ep6 = _getbitu2(b, 46, 6, 60, 16)
    d["sqrtA"] = _getbitu3(b, 76, 6, 90, 22, 120, 4) * P2(-19)
    cicp6 = _getbits(b, 124, 10)
    b = pg[7]
    cicp7 = _getbitu2(b, 46, 6, 60, 2)
    d["cis"] = _getbits(b, 62, 18) * P2(-31)
    d["toe"] = _getbitu2(b, 80, 2, 90, 15) * 8.0
    i0p7 = _getbits2(b, 105, 7, 120, 14)
    b = pg[8]
    i0p8 = _getbitu2(b, 46, 6, 60, 5)
    d["crc"] = _getbits2(b, 65, 17, 90, 1) * P2(-6)
    d["crs"] = _getbits(b, 91, 18) * P2(-6)
    OMGdp8 = _getbits2(b, 109, 3, 120, 16)
    b = pg[9]
    OMGdp9 = _getbitu(b, 46, 5)
    d["OMG0"] = _getbits3(b, 51, 1, 60, 22, 90, 9) * P2(-31) * SC2RAD
    omgp9 = _getbits2(b, 99, 13, 120, 14)
    b = pg[10]
    omgp10 = _getbitu(b, 46, 5)
    d["idot"] = _getbits2(b, 51, 1, 60, 13) * P2(-43) * SC2RAD
    if toc != d["toe"]:
        return None
    d["toc"] = toc
    d["f1"] = _merge_s(f1p3, f1p4, 18) * P2(-50)
    d["cuc"] = _merge_s(cucp4, cucp5, 4) * P2(-31)
    d["e"] = ((ep5 << 22) + ep6) * P2(-33)
    d["cic"] = _merge_s(cicp6, cicp7, 8) * P2(-31)
    d["i0"] = _merge_s(i0p7, i0p8, 11) * P2(-31) * SC2RAD
    d["OMGd"] = _merge_s(OMGdp8, OMGdp9, 5) * P2(-43) * SC2RAD
    d["omg"] = _merge_s(omgp9, omgp10, 5) * P2(-31) * SC2RAD
    return d


# ----------------------------------------------------------------------------- GLONASS strings
def _glo_string(p):
    """SFRBX GLONASS (4 words) -> (string number, 10-byte string) or None."""
    words = struct.unpack_from("<4I", p, 8)
    v = 0
    for w in words:
        v = (v << 32) | w
    buf = v.to_bytes(16, "big")
    m = _getbitu(buf, 1, 4)
    return (m, buf[:10]) if 1 <= m <= 15 else None


def _glo_eph(s, t_gps):
    """s: {1..4: 10-byte strings}; t_gps: receiver GPS time of week when string 4 arrived."""
    b = s[1] + s[2] + s[3] + s[4]
    i = 1
    frn1 = _getbitu(b, i, 4); i += 4 + 2 + 2
    i += 5 + 6 + 1                                             # tk (frame time)
    vx = _getbitg(b, i, 24) * P2(-20) * 1e3; i += 24
    ax = _getbitg(b, i, 5) * P2(-30) * 1e3; i += 5
    x = _getbitg(b, i, 27) * P2(-11) * 1e3; i += 27 + 4
    frn2 = _getbitu(b, i, 4); i += 4
    svh = _getbitu(b, i, 1); i += 1 + 2 + 1
    tb = _getbitu(b, i, 7); i += 7 + 5
    vy = _getbitg(b, i, 24) * P2(-20) * 1e3; i += 24
    ay = _getbitg(b, i, 5) * P2(-30) * 1e3; i += 5
    y = _getbitg(b, i, 27) * P2(-11) * 1e3; i += 27 + 4
    frn3 = _getbitu(b, i, 4); i += 4 + 1
    gamn = _getbitg(b, i, 11) * P2(-40); i += 11 + 1 + 2
    ln = _getbitu(b, i, 1); i += 1
    vz = _getbitg(b, i, 24) * P2(-20) * 1e3; i += 24
    az = _getbitg(b, i, 5) * P2(-30) * 1e3; i += 5
    z = _getbitg(b, i, 27) * P2(-11) * 1e3; i += 27 + 4
    frn4 = _getbitu(b, i, 4); i += 4
    taun = _getbitg(b, i, 22) * P2(-30); i += 22 + 5 + 5 + 14 + 1 + 4 + 3 + 11
    slot = _getbitu(b, i, 5)
    if (frn1, frn2, frn3, frn4) != (1, 2, 3, 4) or not 1 <= slot <= 24:
        return None, None
    # tb: 15-minute index in Moscow time (UTC + 3 h) -> GPS time of week (leap seconds from GPS - UTC)
    t_utc = t_gps - 18.0
    day0 = np.floor(t_utc / 86400.0) * 86400.0
    toe = day0 + tb * 900.0 - 10800.0
    toe += 86400.0 * np.round((t_utc - toe) / 86400.0)
    return dict(toe=toe + 18.0, iode=tb, taun=taun, gamn=gamn, x=x, y=y, z=z, vx=vx, vy=vy, vz=vz,
                ax=ax, ay=ay, az=az, svh=svh | ln), slot


# ----------------------------------------------------------------------------- reader
EPH_KEYS = ["prn", "sys", "week", "svh", "iodc", "iode", "tgd", "toc", "f0", "f1", "f2", "crs", "deln", "M0",
            "cuc", "e", "cus", "sqrtA", "toe", "cic", "OMG0", "cis", "i0", "crc", "omg", "OMGd", "idot"]
GEPH_KEYS = ["prn", "toe", "iode", "taun", "gamn", "x", "y", "z", "vx", "vy", "vz", "ax", "ay", "az", "svh", "frq"]


class Nav:
    """Broadcast ephemerides: kep (Keplerian: GPS, QZSS, Galileo, BeiDou; columns EPH_KEYS) and
    glo (GLONASS; columns GEPH_KEYS). len() = total number of ephemerides."""

    def __init__(self, kep, glo):
        self.kep = kep.reshape(-1, len(EPH_KEYS))
        self.glo = glo.reshape(-1, len(GEPH_KEYS))

    def __len__(self):
        return len(self.kep) + len(self.glo)

    def count(self):
        sats = list(self.kep[:, 0]) + list(self.glo[:, 0])
        out = {}
        for s in set(int(v) for v in sats):
            out.setdefault(SYS_LETTER.get(s // 100, "?"), set()).add(s)
        return {k: len(v) for k, v in sorted(out.items())}


def _parse(path):
    with open(path, "rb") as f:
        buf = f.read()

    ep_t, ep_week = [], []
    cols = {k: [] for k in ("ep", "prn", "sig", "frq", "pr", "cno", "prstd", "dop", "dopstd", "lock")}
    lnav, gal_w, bds_sf, bds_pg, glo_s, glo_frq = {}, {}, {}, {}, {}, {}
    kep, glo, seen, ion = [], [], set(), None
    t_now = np.nan                         # GPS time of week of the latest RAWX (for GLONASS toe)

    def add_kep(sat, sysid, e):
        key = (sat, e["iode"], e["toe"])
        if key not in seen:
            seen.add(key)
            e = {**e, "prn": sat, "sys": sysid}
            kep.append([e[k] for k in EPH_KEYS])

    for cls, mid, p in iter_ubx(buf):
        if cls == 0x02 and mid == 0x15 and len(p) >= 16:              # RXM-RAWX
            tow, week, _, nm = struct.unpack_from("<dHbB", p, 0)
            if len(p) < 16 + 32 * nm:
                continue
            k = len(ep_t)
            ep_t.append(tow)
            ep_week.append(week)
            t_now = tow
            best = {}                                                 # sat -> (preference rank, offset)
            for j in range(nm):
                o = 16 + 32 * j
                gnss, sv, sig = p[o + 20], p[o + 21], p[o + 22]
                if gnss not in SIGNALS or sig not in SIGNALS[gnss] or not (p[o + 30] & 1):   # prValid
                    continue
                rank = SIGNALS[gnss].index(sig)
                sat = 100 * gnss + sv
                if sat not in best or rank < best[sat][0]:
                    best[sat] = (rank, o)
            for sat, (_, o) in best.items():
                cols["ep"].append(k)
                cols["prn"].append(sat)
                cols["sig"].append(p[o + 22])
                cols["frq"].append(p[o + 23] - 7)                    # GLONASS frequency channel
                cols["pr"].append(struct.unpack_from("<d", p, o)[0])
                cols["cno"].append(p[o + 26])
                cols["prstd"].append(0.01 * 2 ** (p[o + 27] & 0x0F))
                cols["dop"].append(struct.unpack_from("<f", p, o + 16)[0])
                cols["dopstd"].append(0.002 * 2 ** (p[o + 29] & 0x0F))
                cols["lock"].append(struct.unpack_from("<H", p, o + 24)[0] / 1000.0)   # carrier lock time, s (rerun fix)

        elif cls == 0x02 and mid == 0x13 and len(p) >= 8:            # RXM-SFRBX
            gnss, sv, sig, frq, nw = p[0], p[1], p[2], p[3], p[4]
            if len(p) < 8 + 4 * nw:
                continue
            sat = 100 * gnss + sv
            if gnss in (GPS, QZS) and sig == 0 and nw == 10:           # LNAV (L1 C/A)
                words = struct.unpack_from("<10I", p, 8)
                b = bytearray(30)
                for w, word in enumerate(words):                      # 24 data bits per word
                    b[3 * w:3 * w + 3] = ((word >> 6) & 0xFFFFFF).to_bytes(3, "big")
                if b[0] != 0x8B:
                    continue
                sfid = _getbitu(b, 43, 3)
                if sfid in (1, 2, 3):
                    lnav.setdefault(sat, {})[sfid] = {1: _sf1, 2: _sf2, 3: _sf3}[sfid](b)
                    s = lnav[sat]
                    if len(s) == 3 and s[1]["iodc"] & 0xFF == s[2]["iode"] == s[3]["iode3"]:
                        add_kep(sat, gnss, {**s[1], **s[2], **s[3]})
                elif sfid == 4 and ion is None and gnss == GPS:
                    ion = _sf4_ion(b)
            elif gnss == GAL and nw == 8:                              # I/NAV (E1B or E5b I)
                r = _gal_word(p)
                if r is None:
                    continue
                wtype, word = r
                w = gal_w.setdefault(sat, {})
                w[wtype] = word
                if wtype in (1, 2, 3, 4, 5) and all(k in w for k in (1, 2, 3, 4, 5)):
                    e = _gal_inav(w)
                    if e is not None and e[1] == sv:
                        add_kep(sat, GAL, e[0])
            elif gnss == BDS and nw == 10 and sig in (0, 1):           # B1I D1 / D2
                b, words = _bds_words(p)
                fid = (words[0] >> 12) & 0x07
                if not 1 <= fid <= 5:
                    continue
                if bds_geo(sat):
                    if fid != 1:
                        continue
                    pgn = (words[1] >> 14) & 0x0F
                    if not 1 <= pgn <= 10:
                        continue
                    pg = bds_pg.setdefault(sat, {})
                    pg[pgn] = b
                    if pgn == 10 and all(k in pg for k in (1, 3, 4, 5, 6, 7, 8, 9, 10)):
                        e = _bds_d2(pg)
                        if e is not None:
                            add_kep(sat, BDS, e)
                else:
                    s = bds_sf.setdefault(sat, {})
                    s[fid] = b
                    if fid == 3 and all(k in s for k in (1, 2, 3)):
                        e = _bds_d1(s[1], s[2], s[3])
                        if e is not None:
                            add_kep(sat, BDS, e)
            elif gnss == GLO and nw == 4 and np.isfinite(t_now):        # L1 OF strings
                r = _glo_string(p)
                if r is None:
                    continue
                m, s_ = r
                s = glo_s.setdefault(sat, {})
                s[m] = (s_, t_now)
                glo_frq[sat] = frq - 7
                if m == 4 and all(k in s for k in (1, 2, 3)) and t_now - min(s[k][1] for k in (1, 2, 3, 4)) < 12:
                    e, slot = _glo_eph({k: s[k][0] for k in (1, 2, 3, 4)}, t_now)
                    if e is not None and slot == sv:
                        key = (sat, e["iode"], e["toe"])
                        if key not in seen:
                            seen.add(key)
                            e.update(prn=sat, frq=glo_frq[sat])
                            glo.append([e[k] for k in GEPH_KEYS])

    obs = dict(t=np.array(ep_t), week=np.array(ep_week),
               ep=np.array(cols["ep"], int), prn=np.array(cols["prn"], int), sig=np.array(cols["sig"], int),
               frq=np.array(cols["frq"], int), pr=np.array(cols["pr"]), cno=np.array(cols["cno"], float),
               prstd=np.array(cols["prstd"]), dop=np.array(cols["dop"]), dopstd=np.array(cols["dopstd"]),
               lock=np.array(cols["lock"]))
    nav = Nav(np.array(kep, dtype=np.float64), np.array(glo, dtype=np.float64))
    return obs, nav, (np.array(ion) if ion is not None else np.full(8, np.nan))


def add_signal_info(obs):
    """Derived per-measurement fields: sys (u-blox gnssId), freq (Hz), lam (wavelength, m)."""
    sys_ = obs["prn"] // 100
    freq = np.where(sys_ == BDS, FREQ_B1I, FREQ_L1)
    freq = np.where(sys_ == GLO, GLO_F0 + obs["frq"] * GLO_DF, freq)
    obs["sys"], obs["freq"], obs["lam"] = sys_, freq, C / freq
    return obs


def select_systems(obs, systems):
    """Keep only the measurements of the systems in `systems` (letters, e.g. "GE"; RTKLIB convention)."""
    keep = np.isin(obs["prn"] // 100, [LETTER_SYS[c] for c in systems.upper()])
    out = {k: (v[keep] if len(v) == len(keep) and k not in ("t", "week") else v) for k, v in obs.items()}
    return out


def read_raw(path, cache_dir=None, systems="GREJC"):
    """Return (obs, nav, ion).

    obs: dict of arrays. Epochs: t (receiver GPS time of week, s), week. Measurements (flat, one per
         satellite and epoch, L1 band): ep (epoch index), prn (satellite number 100*gnssId + svId), sig
         (RAWX sigId), frq (GLONASS channel), pr (m), cno (dB-Hz), prstd (m, receiver's estimate),
         dop (Hz, positive = satellite approaching), dopstd (Hz), sys, freq (Hz), lam (m).
    nav: Nav with complete, consistent broadcast ephemerides of every system found.
    ion: GPS Klobuchar [a0..a3, b0..b3] (NaN if never broadcast in the file).
    systems: letters of the systems to keep (G GPS, R GLONASS, E Galileo, J QZSS, C BeiDou).
    The parse is cached as <cache_dir>/<name>_raw_v3.npz (parsing in pure Python takes a while).
    """
    cache = None
    obs = None
    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)
        cache = os.path.join(cache_dir, os.path.splitext(os.path.basename(path))[0] + "_raw_v3.npz")
        if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(path):
            z = np.load(cache)
            obs = {k[4:]: z[k] for k in z.files if k.startswith("obs_")}
            nav, ion = Nav(z["kep"], z["glo"]), z["ion"]
    if obs is None:
        obs, nav, ion = _parse(path)
        if cache:
            np.savez(cache, kep=nav.kep, glo=nav.glo, ion=ion, **{"obs_" + k: v for k, v in obs.items()})
    obs = select_systems(add_signal_info(obs), systems)
    return obs, nav, ion
