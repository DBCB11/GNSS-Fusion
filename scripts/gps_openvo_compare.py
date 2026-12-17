"""
Shared helpers for comparing / fusing GNSS with OpenVO (rewritten 14/12/2026; the original was lost):

parse_sync(s)            'frame:itow_ms,frame:itow_ms,...' (scripts/drives.sh SYNC) -> (frames, itow_ms) arrays
frame_index_ytb(video)   original video frame number of every image that data/process_ytb.py saved (10 Hz of
                         container time), cached as .npy
robust_fit(A, B, w)      2D similarity B ~ k R A + t (Umeyama), refitted 3 times without the points farther than
                         max(2.5 m, 2.5 x median residual)  -> R (2x2), k, t
"""
import os

import numpy as np


def parse_sync(s):
    pairs = [p.split(":") for p in s.split(",") if p.strip()]
    f = np.array([float(a) for a, _ in pairs])
    it = np.array([float(b) for _, b in pairs])
    o = np.argsort(f)
    return f[o], it[o]


def frame_index_ytb(video, cache=None, target_hz=10):
    """Same selection rule as data/process_ytb.py: a frame is saved when its position (CAP_PROP_POS_MSEC after
    read) reaches the next multiple of 1/target_hz."""
    if cache and os.path.exists(cache):
        return np.load(cache)
    import cv2
    cap = cv2.VideoCapture(video)
    period, next_t, idx, i = 1.0 / target_hz, 0.0, [], 0
    while True:
        ok = cap.grab()
        if not ok:
            break
        t = cap.get(cv2.CAP_PROP_POS_MSEC) / 1000.0
        if t >= next_t:
            idx.append(i)
            next_t += period
        i += 1
    cap.release()
    idx = np.array(idx)
    if cache:
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        np.save(cache, idx)
    return idx


def _umeyama(A, B, w):
    ws = w / w.sum()
    ma, mb = ws @ A, ws @ B
    A0, B0 = A - ma, B - mb
    C = (B0 * ws[:, None]).T @ A0
    U, S, Vt = np.linalg.svd(C)
    D = np.diag([1.0, np.sign(np.linalg.det(U @ Vt)) or 1.0])
    R = U @ D @ Vt
    k = np.trace(np.diag(S) @ D) / (ws @ np.sum(A0 ** 2, 1))
    return R, k, mb - k * R @ ma


def robust_fit(A, B, w=None, iters=3, min_cut=2.5, mult=2.5):
    A, B = np.asarray(A, float), np.asarray(B, float)
    w = np.ones(len(A)) if w is None else np.asarray(w, float)
    keep = np.ones(len(A), bool)
    R, k, t = _umeyama(A, B, w)
    for _ in range(iters):
        e = np.linalg.norm(B - (k * A @ R.T + t), axis=1)
        keep = e <= max(min_cut, mult * np.median(e))
        if keep.sum() < 3:
            break
        R, k, t = _umeyama(A[keep], B[keep], w[keep])
    return R, k, t
