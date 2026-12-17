"""
UBX stream reader shared by the GNSS scripts, and the receiver's own NAV-PVT solution.

iter_ubx(buf)            yields (class, id, payload) of every UBX frame with a valid checksum
read_nav_pvt(path)       NAV-PVT epochs as numpy arrays (itow in ms, lat/lon in deg, heights in m, gSpeed in m/s,
                         headMot in deg, accuracies in m, carrSoln / diffSoln flags)

Rewritten on 14/12/2026 from how the other scripts use it (the original was lost with the drive).
"""
import struct

import numpy as np


def iter_ubx(buf):
    """Every UBX frame in buf: (cls, mid, payload). Frames with a bad checksum are skipped."""
    n = len(buf)
    i = buf.find(b"\xb5\x62")
    while 0 <= i and i + 8 <= n:
        cls, mid, ln = buf[i + 2], buf[i + 3], buf[i + 4] | (buf[i + 5] << 8)
        end = i + 6 + ln
        if end + 2 > n:
            break
        # Fletcher-8 over class..payload: ca = sum(b), cb = sum((m - j) * b_j), j = 0..m-1
        x = np.frombuffer(buf, np.uint8, end - i - 2, i + 2).astype(np.int64)
        ca = int(x.sum()) & 0xFF
        cb = int(np.dot(np.arange(len(x), 0, -1), x)) & 0xFF
        if ca == buf[end] and cb == buf[end + 1]:
            yield cls, mid, buf[i + 6:end]
            i = buf.find(b"\xb5\x62", end + 2)
        else:
            i = buf.find(b"\xb5\x62", i + 2)


def read_nav_pvt(path, spp_only=False):
    """UBX-NAV-PVT (0x01 0x07, 92 bytes) epochs with a 3D fix (gnssFixOK set).

    spp_only: drop epochs with an RTK (carrSoln) or differential (diffSoln) solution.
    Duplicate iTOW values keep the first message.
    """
    with open(path, "rb") as f:
        buf = f.read()
    rows, seen = [], set()
    for cls, mid, p in iter_ubx(buf):
        if cls != 0x01 or mid != 0x07 or len(p) != 92:
            continue
        itow, year, month, day, hour, minute, second, valid = struct.unpack_from("<IHBBBBBB", p, 0)
        nano = struct.unpack_from("<i", p, 16)[0]
        fix, flags, nsv = p[20], p[21], p[23]
        if fix != 3 or not flags & 1 or itow in seen:
            continue
        carr, diff = flags >> 6, flags & 2
        if spp_only and (carr or diff):
            continue
        seen.add(itow)
        lon, lat, h_ell, h_msl = struct.unpack_from("<iiii", p, 24)
        h_acc, v_acc = struct.unpack_from("<II", p, 40)
        vel_n, vel_e, vel_d, g_speed, head_mot = struct.unpack_from("<iiiii", p, 48)
        s_acc, head_acc = struct.unpack_from("<II", p, 68)
        p_dop = struct.unpack_from("<H", p, 76)[0]
        rows.append((itow, year, month, day, hour, minute, second, nano, fix, flags, carr, 1 if diff else 0, nsv,
                     lat * 1e-7, lon * 1e-7, h_ell * 1e-3, h_msl * 1e-3, h_acc * 1e-3, v_acc * 1e-3,
                     vel_n * 1e-3, vel_e * 1e-3, vel_d * 1e-3, g_speed * 1e-3, head_mot * 1e-5,
                     s_acc * 1e-3, head_acc * 1e-5, p_dop * 0.01))
    keys = ("itow", "year", "month", "day", "hour", "minute", "second", "nano", "fix", "flags", "carr", "diff", "nsv",
            "lat", "lon", "h_ell", "h_msl", "h_acc", "v_acc", "vel_n", "vel_e", "vel_d", "g_speed", "head_mot",
            "s_acc", "head_acc", "p_dop")
    a = np.array(rows, dtype=float).reshape(-1, len(keys))
    order = np.argsort(a[:, 0], kind="stable")
    out = {k: a[order, j] for j, k in enumerate(keys)}
    for k in ("itow", "year", "month", "day", "hour", "minute", "second", "nano", "fix", "flags", "carr", "diff", "nsv"):
        out[k] = out[k].astype(np.int64)
    return out
