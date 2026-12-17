"""
Protocol v2 helper still used by protocol v3 (scripts/turn_stress.py); rewritten 14/12/2026, only rtk_on survives.

rtk_on(ref, t, max_sig)  reference availability at the times t (GPS time of week, s): the reference epoch with the
                         same time (0.1 s resolution) that is RTK fixed (Q = 1) or float (Q = 2) with horizontal
                         sigma < max_sig  -> (good, lat, lon); lat / lon NaN where not good
"""
import numpy as np


def rtk_on(ref, t, max_sig=0.5):
    t = np.asarray(t, float)
    pos = {k: i for i, k in enumerate(np.round(ref["t"] * 10).astype(np.int64))}
    j = np.array([pos.get(k, -1) for k in np.round(t * 10).astype(np.int64)], dtype=np.int64)
    ok = j >= 0
    jj = np.where(ok, j, 0)
    good = ok & ((ref["q"][jj] == 1) | ((ref["q"][jj] == 2) & (ref["sh"][jj] < max_sig)))
    lat = np.where(good, ref["lat"][jj], np.nan)
    lon = np.where(good, ref["lon"][jj], np.nan)
    return good, lat, lon
