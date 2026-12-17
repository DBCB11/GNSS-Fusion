"""
Reference helpers (rewritten 14/12/2026; the original was lost):

read_pos(path)   RTKLIB-style .pos (GPST date/time, lat, lon, height, Q, ns, sdn, sde, sdu, ...) -> dict of arrays:
                 t (GPS time of week, s), lat, lon (deg), h, q, ns, sdn, sde, sdu, sh = horizontal sigma
                 sqrt(sdn^2 + sde^2)
en_diff(la1, lo1, la2, lo2)   east / north difference (1 - 2), m, on the WGS84 ellipsoid (local tangent plane)
"""
import datetime

import numpy as np

A_WGS84, E2_WGS84 = 6378137.0, 6.69437999014e-3


def read_pos(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("%") or not line.strip():
                continue
            v = line.split()
            y, mo, d = (int(x) for x in v[0].split("/"))
            hh, mm, ss = v[1].split(":")
            dow = (datetime.date(y, mo, d).weekday() + 1) % 7          # GPS week starts on Sunday
            t = dow * 86400 + int(hh) * 3600 + int(mm) * 60 + float(ss)
            rows.append([t] + [float(x) for x in v[2:10]])
    a = np.array(rows).reshape(-1, 9)
    out = dict(t=a[:, 0], lat=a[:, 1], lon=a[:, 2], h=a[:, 3], q=a[:, 4].astype(int), ns=a[:, 5].astype(int),
               sdn=a[:, 6], sde=a[:, 7], sdu=a[:, 8])
    out["sh"] = np.hypot(out["sdn"], out["sde"])
    return out


def en_diff(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = (np.asarray(x, float) for x in (la1, lo1, la2, lo2))
    phi = np.radians(la2)
    s = np.sin(phi)
    rn = A_WGS84 / np.sqrt(1 - E2_WGS84 * s ** 2)              # prime vertical radius
    rm = rn * (1 - E2_WGS84) / (1 - E2_WGS84 * s ** 2)          # meridian radius
    dlon = (lo1 - lo2 + 180.0) % 360.0 - 180.0
    return np.radians(dlon) * rn * np.cos(phi), np.radians(la1 - la2) * rm
