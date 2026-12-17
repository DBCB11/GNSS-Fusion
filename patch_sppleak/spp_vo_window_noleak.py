"""
Sliding-window positioning from raw GPS pseudoranges (+ Doppler) + OpenVO, solved as a batch robust
least squares in every window (no Kalman filter).

Windows: one window starts at every GNSS epoch N and holds the epochs N, N+1, ... within --window
seconds (5 s ~ 25 epochs at 5 Hz); the next window starts at N+1. Every epoch is in many windows;
the overlapping window solutions are joined by a tridiagonal least squares (see stitch()).

Unknowns in a window (epochs l = 0..M-1):
    p_l = (E, N, U)  receiver position, m (local ENU frame)
    b_l, d_l         receiver clock (m) and clock drift (m/s)
    h_l              camera heading, rad, clockwise from north
    v_l              receiver velocity (ENU), m/s
    s                log scale of OpenVO (one per window)
Factors:
    pseudorange   rho_lj = |p_l - sat_j| + b_l                      sigma by elevation & C/N0, Cauchy
    Doppler       rr_lj  = e_lj.(vsat_j - v_l) + d_l                 (--no-doppler to drop), Cauchy
    OpenVO move   (p_{l+1} - p_l)_EN = e^s R(h_l) d_l               (--no-vo to drop), Cauchy
    OpenVO turn   h_{l+1} - h_l = dyaw_l + wb*dt         wb: OpenVO yaw-rate bias (one per window)
    kinematics    p_{l+1} - p_l = (v_l + v_{l+1}) dt / 2,   v_{l+1} - v_l ~ acceleration
    clock         b_{l+1} - b_l = (d_l + d_{l+1}) dt / 2,   d_{l+1} - d_l ~ random walk
    height        U_{l+1} - U_l ~ 0                                  road is locally smooth
    priors        s and h_l from a 60 s OpenVO/SPP alignment (slow, outlier-trimmed)
Baseline for comparison: robust single-epoch SPP from the same corrected pseudoranges.

Example:
    python scripts/spp_vo_window.py --out results_test/SPP_DOP_VO
    python scripts/spp_vo_window.py --no-doppler --out results_test/SPP_VO
"""
import argparse
import json
import os
import sys
import time
from types import SimpleNamespace

import cv2
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gps_spp as G  # noqa: E402
from gps_openvo_compare import frame_index_ytb, parse_sync, robust_fit  # noqa: E402
from ubx_pvt import read_nav_pvt  # noqa: E402
from ubx_raw import read_raw, sat_name  # noqa: E402

NS = 9                       # states per epoch: E, N, U, b, h, vE, vN, vU, d
B, H, V, DR = 3, 4, 5, 8     # column of clock, heading, velocity (3), clock drift


# ============================================================================= inputs
def load_vo(args, t):
    """OpenVO motion between consecutive GNSS epochs t: step (right, forward) in the camera frame
    of the earlier epoch, and yaw change (rad, + = right turn). Also the VO time span."""
    poses = np.loadtxt(args.poses).reshape(-1, 3, 4)
    if args.frames == "ytb":
        fidx = frame_index_ytb(args.video, "results_test/GPS_COMPARE/frame_idx_ytb.npy")
    else:
        fidx = args.start_frame + np.arange(len(poses))
    fidx = fidx[:len(poses)]
    sf, sit = parse_sync(args.sync)
    t_vo = np.interp(fidx, sf, sit) / 1000.0 + args.lag

    P = np.column_stack([np.interp(t, t_vo, poses[:, j, 3]) for j in range(3)])
    k = np.clip(np.searchsorted(t_vo, t), 0, len(t_vo) - 1)
    d_cam = np.einsum("nji,nj->ni", poses[k[:-1], :, :3], P[1:] - P[:-1])
    Rw = poses[:, :, :3]
    Rrel = np.einsum("nji,njk->nik", Rw[:-1], Rw[1:])
    yaw_cum = np.concatenate([[0.0], np.cumsum(np.arctan2(Rrel[:, 0, 2], Rrel[:, 2, 2]))])
    dyaw = np.diff(np.interp(t, t_vo, yaw_cum))
    return d_cam[:, [0, 2]], dyaw, (t_vo[0], t_vo[-1]), (sf, sit)


def parse_clock(s):
    """'615', '10:15' or '1:00:15' -> seconds."""
    v = 0.0
    for part in str(s).strip().split(":"):
        v = v * 60 + float(part)
    return v


def chain_vo(d, dyaw):
    """2D VO track (x right, y forward of the first epoch) from per-step motion."""
    th, p, A = 0.0, np.zeros(2), [np.zeros(2)]
    for (r, f), dy in zip(d, dyaw):
        p = p + np.array([r * np.cos(th) + f * np.sin(th), -r * np.sin(th) + f * np.cos(th)])
        th += dy
        A.append(p.copy())
    return np.array(A)


def align_long(t, EN, ok, d, dyaw, span=60.0, every=5.0, min_travel=40.0, causal=False):
    """Slow OpenVO -> ENU alignment from long windows: the whole OpenVO track is fitted (rotation +
    scale, outliers trimmed) onto per-epoch SPP over span-second windows every `every` seconds.

    Returns, per epoch: heading prior h = theta + psi (rad, clockwise from north; psi = OpenVO's own
    cumulative yaw), log-scale prior, OpenVO yaw-rate bias prior (rad/s), a flag where a fit was available
    nearby, and the drive median scale.
    Short windows cannot see heading or scale under heavy multipath; over a minute SPP errors average out
    while OpenVO's yaw drift stays small.
    causal: each fit uses the span seconds BEFORE its time, and an epoch takes the latest fit made up to
    its own time (held, not interpolated); before the first fit (warm-up) the first fit is used.
    """
    A = chain_vo(d, dyaw)
    psi = np.concatenate([[0.0], np.cumsum(dyaw)])
    tc, th, ks = [], [], []
    lo, hi = (span, 0.0) if causal else (span / 2, span / 2)
    for c in np.arange(t[0] + lo, t[-1] - hi + every, every):
        idx = np.arange(np.searchsorted(t, c - lo), np.searchsorted(t, c + hi))
        good = idx[ok[idx]]
        if len(good) < 0.5 * len(idx) or len(idx) < 50:
            continue
        if np.hypot(*np.diff(A[idx], axis=0).T).sum() * 1.3 < min_travel:   # too little motion
            continue
        R, k, _ = robust_fit(A[good], EN[good], None)
        tc.append(c)
        th.append(np.arctan2(R[0, 1], R[1, 1]))          # ENU heading of the OpenVO track's forward axis
        ks.append(k)
    tc, th, ks = np.array(tc), np.unwrap(np.array(th)), np.array(ks)
    lk = np.log(np.clip(ks, 0.3, 3.0))
    # OpenVO's yaw drifts steadily (a gyro-like bias, ~0.4-1 deg/s on drive 03/09), so theta changes
    # in time; its rate is the yaw-rate bias of OpenVO
    rate = np.concatenate([[0.0], np.diff(th) / np.diff(tc)])
    if causal:
        # a fit over [c - span, c] describes the middle of that span: extrapolate it to the present with
        # the median rate of the last 6 fits (all from the past)
        rate = np.array([np.median(rate[max(1, k - 5):k + 1]) if k else 0.0 for k in range(len(rate))])
        last = np.maximum(np.searchsorted(tc, t, side="right") - 1, 0)
        theta = th[last] + rate[last] * (t - (tc[last] - span / 2))
        logk, omega = lk[last], rate[last]
    else:
        theta, logk = np.interp(t, tc, th), np.interp(t, tc, lk)
        omega = np.interp(t, tc, np.gradient(th, tc))
    near = np.abs(t - tc[np.clip(np.searchsorted(tc, t), 0, len(tc) - 1)]) < span
    return theta + psi, logk, omega, near, float(np.median(ks))


# ============================================================================= window solver
class Window:
    """State x = [E, N, U, b, h, vE, vN, vU, d] per epoch, then log-scale s of OpenVO."""

    def __init__(self, D, a, b, args):
        """Epochs a..b-1 (global indices)."""
        self.a, self.M, self.args = a, b - a, args
        self.carry = False                                  # set by the driver: carry-over prior on epoch a
        self.s0 = D["logk"][a:b].mean()                     # priors from the long-window alignment
        self.w0 = D["omega"][a:b].mean()
        self.sig_s, self.sig_w = args.sig_scale_prior, np.radians(args.sig_yaw_bias)   # (--scale-hold resets them)
        self.h_prior = D["h_prior"][a:b]
        lo, hi = D["bounds"][a], D["bounds"][b]
        m = D["order"][lo:hi]
        self.mloc = D["ep"][m] - a                          # local epoch of each measurement
        self.S, self.rho, self.sig = D["sat"][m], D["rho"][m], D["sig"][m]
        self.pr_on = D["pr_on"][m]                          # False inside --no-pr intervals
        self.prn = D["prn"][m]
        self.VS, self.rr, self.sigd = D["vsat"][m], D["rr"][m], D["sigd"][m]
        self.meas = m
        self.d, self.dyaw = D["d_vo"][a:b - 1], D["dyaw"][a:b - 1]
        self.dt = np.diff(D["t"][a:b])
        self.iS = NS * self.M
        self.iW = NS * self.M + 1                           # OpenVO yaw-rate bias, rad/s
        self.n = NS * self.M + 2
        self.has_gnss = self.pr_on.sum() >= 10              # enough pseudoranges to anchor the window absolutely
        # anchor quality: median number of clean strong satellites per epoch -> floor of the anchor sigma
        n_clean = np.bincount(self.mloc[D["clean"][m] & self.pr_on], minlength=self.M)
        self.anchor_sig = float(np.interp(np.median(n_clean), [3, 4, 5, 6], [15.0, 5.0, 2.0, 0.5]))

    def unpack(self, x):
        """Per-epoch states (M, NS), OpenVO log-scale, OpenVO yaw-rate bias."""
        return x[:self.iS].reshape(self.M, NS), x[self.iS], x[self.iW]

    def vo_pred(self, X, s):
        h = X[:-1, H]
        rr, ff = self.d[:, 0], self.d[:, 1]
        es = np.exp(s)
        pred = es * np.column_stack([ff * np.sin(h) + rr * np.cos(h), ff * np.cos(h) - rr * np.sin(h)])
        dpred_dh = es * np.column_stack([ff * np.cos(h) - rr * np.sin(h), -ff * np.sin(h) - rr * np.cos(h)])
        return pred, dpred_dh

    def residuals(self, x, w_pr, w_dop, w_vo):
        """Whitened residual vector r and its Jacobian J = dr/dx (dense)."""
        A, M = self.args, self.M
        X, s, wb = self.unpack(x)
        rows_r, rows_J = [], []

        def add(r, sig, *entries):
            """Factor rows r/sig; entries = (column index array, d r / d x array) pairs."""
            J = np.zeros((len(r), self.n))
            k = np.arange(len(r))
            for cols, vals in entries:
                J[k, cols] = vals / sig
            rows_r.append(r / sig)
            rows_J.append(J)

        col = lambda l, i: NS * l + i  # noqa: E731
        l = self.mloc
        diff = X[l, :3] - self.S
        dist = np.linalg.norm(diff, axis=1)
        u = diff / dist[:, None]                                 # unit vector satellite -> receiver
        sp = np.where(self.pr_on, self.sig / np.sqrt(w_pr), np.inf)   # pseudorange (off in --no-pr intervals)
        add(self.rho - dist - X[l, B], sp,
            *[(col(l, j), -u[:, j]) for j in range(3)], (col(l, B), -np.ones(len(l))))
        if A.use_doppler:                                         # Doppler range rate
            # rr = e.(vsat - v) + d with e = -u (receiver -> satellite)
            sd = self.sigd / np.sqrt(w_dop)
            r = self.rr + np.einsum("ij,ij->i", u, self.VS - X[l, V:V + 3]) - X[l, DR]
            add(r, sd, *[(col(l, V + j), -u[:, j]) for j in range(3)], (col(l, DR), -np.ones(len(l))))

        if M > 1:
            k = np.arange(M - 1)
            one = np.ones(M - 1)
            dt = self.dt
            if A.use_vo:
                pred, dpred_dh = self.vo_pred(X, s)
                step = np.hypot(*pred.T)
                sv = (A.sig_vo_abs + A.sig_vo_rel * step) / np.sqrt(w_vo)
                for ax in range(2):                               # OpenVO translation, E and N
                    add(X[1:, ax] - X[:-1, ax] - pred[:, ax], sv,
                        (col(k + 1, ax), one), (col(k, ax), -one), (col(k, H), -dpred_dh[:, ax]),
                        (np.full(M - 1, self.iS), -pred[:, ax]))
                add(X[1:, H] - X[:-1, H] - self.dyaw - wb * dt, np.radians(A.sig_vo_yaw),   # OpenVO turn
                    (col(k + 1, H), one), (col(k, H), -one), (np.full(M - 1, self.iW), -dt))
            else:
                step = np.hypot(*(X[1:, :2] - X[:-1, :2]).T)
            add(X[1:, 2] - X[:-1, 2], A.sig_up_abs + A.sig_up_rel * step,        # height smoothness
                (col(k + 1, 2), one), (col(k, 2), -one))
            for ax in range(3):                                   # position <-> velocity (trapezoid)
                add(X[1:, ax] - X[:-1, ax] - 0.5 * (X[1:, V + ax] + X[:-1, V + ax]) * dt, A.sig_pv * dt,
                    (col(k + 1, ax), one), (col(k, ax), -one),
                    (col(k + 1, V + ax), -0.5 * dt), (col(k, V + ax), -0.5 * dt))
                add(X[1:, V + ax] - X[:-1, V + ax], A.sig_acc * dt,                # bounded acceleration
                    (col(k + 1, V + ax), one), (col(k, V + ax), -one))
            add(X[1:, B] - X[:-1, B] - 0.5 * (X[1:, DR] + X[:-1, DR]) * dt, A.sig_clk * dt,   # clock
                (col(k + 1, B), one), (col(k, B), -one), (col(k + 1, DR), -0.5 * dt), (col(k, DR), -0.5 * dt))
            add(X[1:, DR] - X[:-1, DR], A.sig_drift * np.sqrt(dt),                # clock drift random walk
                (col(k + 1, DR), one), (col(k, DR), -one))

        add(np.array([s - self.s0]), self.sig_s, (np.array([self.iS]), np.ones(1)))
        add(np.array([wb - self.w0]), self.sig_w, (np.array([self.iW]), np.ones(1)))
        if np.isfinite(self.h_prior).all():                       # heading: whole window ~ one sigma
            h_ref, sh = self.h_prior, A.sig_head_prior
        else:                                                     # no long prior: around the warm start
            h_ref, sh = self.X0[:, H], (A.heading_hold if A.scale_hold > 0 and A.heading_hold > 0 else 90.0)
        add(np.angle(np.exp(1j * (X[:, H] - h_ref))), np.radians(sh) * np.sqrt(M),
            (col(np.arange(M), H), np.ones(M)))
        tiny = 1e4                                                # keeps v, d defined in a 1-epoch window
        for i in (V, V + 1, V + 2, DR):
            add(X[:, i], tiny, (col(np.arange(M), i), np.ones(M)))
        for i in (0, 1, 2, B):                                    # and p, b in a window without GNSS
            add(X[:, i] - self.X0[:, i], 1e3, (col(np.arange(M), i), np.ones(M)))
        if A.carry_prior > 0 and self.carry:                      # oldest epoch: previous windows' estimate
            for i in (0, 1, 2, B):
                add(X[:1, i] - self.X0[:1, i], A.carry_prior, (col(np.zeros(1, int), i), np.ones(1)))
        return np.concatenate(rows_r), np.vstack(rows_J)

    def pr_resid(self, x):
        X = self.unpack(x)[0]
        return self.rho - np.linalg.norm(X[self.mloc, :3] - self.S, axis=1) - X[self.mloc, B]

    def dop_resid(self, x):
        X = self.unpack(x)[0]
        l = self.mloc
        diff = X[l, :3] - self.S
        u = diff / np.linalg.norm(diff, axis=1)[:, None]
        return self.rr + np.einsum("ij,ij->i", u, self.VS - X[l, V:V + 3]) - X[l, DR]

    def vo_resid(self, x):
        X, s, _ = self.unpack(x)
        pred = self.vo_pred(X, s)[0]
        e = np.hypot(*(X[1:, :2] - X[:-1, :2] - pred).T)
        return e / (self.args.sig_vo_abs + self.args.sig_vo_rel * np.hypot(*pred.T))

    def cov_newest(self, x, w_pr, w_dop, w_vo):
        """Covariance (2x2) of the newest epoch's horizontal position at x, and the a-posteriori variance factor
        (whitened residual sum of squares / redundancy)."""
        r, J = self.residuals(x, w_pr, w_dop, w_vo)
        i = NS * (self.M - 1)
        s0 = float(r @ r) / max(len(r) - self.n, 1)
        return np.linalg.inv(J.T @ J + 1e-9 * np.eye(self.n))[i:i + 2, i:i + 2], s0

    def solve(self, x, iters, keep_prior=False):
        """keep_prior: re-solve with the priors of the previous solve (warm start X0 unchanged)."""
        A = self.args
        w_pr = np.ones(len(self.rho))
        w_dop = np.ones(len(self.rho))
        w_vo = np.ones(max(self.M - 1, 0))
        if not keep_prior:
            self.X0 = self.unpack(x)[0].copy()
        if self.args.causal and not self.has_gnss and not keep_prior:
            # causal, no GNSS in the window: nothing here can correct heading, so keep what the previous
            # (GNSS-aided) windows estimated instead of the past-only 60 s alignment (it lags)
            self.h_prior, self.w0 = self.X0[:, H].copy(), self.unpack(x)[2]
        for it in range(iters):
            r, J = self.residuals(x, w_pr, w_dop, w_vo)
            dx = -np.linalg.solve(J.T @ J + 1e-9 * np.eye(self.n), J.T @ r)
            x = x + dx
            if it >= 1:                       # convex Huber first, then Cauchy (rejects outliers fully)
                wf = G.huber_w if it < iters // 2 else G.cauchy_w
                w_pr = wf(self.pr_resid(x) / self.sig, A.cauchy_c)
                if A.use_doppler:
                    w_dop = wf(self.dop_resid(x) / self.sigd, A.cauchy_c)
                if A.use_vo and self.M > 1:
                    w_vo = wf(self.vo_resid(x), A.vo_cauchy_c)
            if it >= 2 and np.abs(dx[:self.iS]).max() < 1e-3:
                break
        return x, w_pr, w_dop, w_vo


def stitch(sol, sol_anchor, args, causal=False, prior=None, sig_q=None, extra=None, good_sig=None, q_epoch=None):
    """Join the overlapping window solutions into one track.
    sol[j, k] = position of epoch j in the window that starts k epochs before it (NaN if none);
    with causal=True, in the window that ENDS k epochs after it.
    sol_anchor = the same, but NaN for windows without GNSS (they give steps, not anchors).
    prior = (position, sigma) for the first epoch, used only when no epoch has an anchor.
    sig_q[j, k] = anchor-quality sigma of each window (few clean satellites -> large); the anchor sigma of
    an epoch is at least the median over its windows, even when the windows agree.
    good_sig: anchors with quality sigma above it are "bad"; their errors (NLOS) are correlated, so the
    n bad anchors together count as ONE measurement (sigma * sqrt(n)), not n independent ones.
    extra = (index, position, sigma): an additional anchor (dead-reckoned last good position).
    q_epoch: per-epoch quality sigma overriding the median of sig_q (e.g. good candidates rejected by a gate).
    Per epoch, the windows give an anchor (median position; its noise = spread between the windows,
    so it is weak where multipath makes windows disagree) and a step to the next epoch (median of the
    in-window motion, which follows OpenVO). The track minimising
        sum |p_j - anchor_j|^2 / sa_j^2  +  sum |p_{j+1} - p_j - step_j|^2 / ss_j^2
    is a tridiagonal least squares per axis, solved directly; anchors get Huber weights (3 rounds).
    """
    from scipy.linalg import solve_banded

    n = len(sol)
    anchor = np.nanmedian(sol_anchor, axis=1)
    dev = np.linalg.norm(sol_anchor[:, :, :2] - anchor[:, None, :2], axis=2)
    sa = np.maximum(1.4826 * np.nanmedian(dev, axis=1), args.sig_anchor_min)
    # an epoch seen by few windows (the newest ones in causal mode) has no meaningful spread yet:
    # use the typical spread of well-covered epochs, inflated by sqrt(full count / count)
    cnt = np.isfinite(sol_anchor[:, :, 0]).sum(1)
    full = cnt.max() if len(cnt) else 0
    few = (cnt > 0) & (cnt < 0.5 * full)
    if few.any() and (cnt >= 0.5 * full).any():
        typical = np.median(sa[cnt >= 0.5 * full])
        sa[few] = np.maximum(sa[few], typical) * np.sqrt(full / cnt[few])
    if sig_q is not None:
        q = np.nanmedian(sig_q, axis=1) if q_epoch is None else q_epoch
        sa = np.where(np.isfinite(q), np.maximum(sa, q), sa)
        if good_sig is not None:
            bad = np.isfinite(q) & (q > good_sig)
            sa[bad] *= np.sqrt(bad.sum())
    no_anchor = np.isnan(anchor[:, 0])                          # epoch seen by no window with GNSS
    anchor[no_anchor] = 0.0
    sa[no_anchor] = 1e3
    if causal:                                                  # same window, epoch j -> j+1
        steps = np.nanmedian(sol[1:, :-1] - sol[:-1, 1:], axis=1)
    else:
        steps = np.nanmedian(sol[1:, 1:] - sol[:-1, :-1], axis=1)
    steps = np.nan_to_num(steps)
    if prior is not None and no_anchor.all():                   # long outage: hold on to the past track
        anchor[0], sa[0], no_anchor[0] = prior[0], prior[1], False
    ss = args.sig_step + 0.02 * np.linalg.norm(steps[:, :2], axis=1)

    p = anchor.copy()
    wa = 1 / sa ** 2
    ws = 1 / ss ** 2
    for _ in range(3):
        ab = np.zeros((3, n))                                   # banded normal matrix
        ab[1] = wa
        if extra is not None:
            ab[1, extra[0]] += 1 / extra[2] ** 2
        ab[1, :-1] += ws
        ab[1, 1:] += ws
        ab[0, 1:] = -ws
        ab[2, :-1] = -ws
        for ax in range(3):
            rhs = wa * anchor[:, ax]
            if extra is not None:
                rhs[extra[0]] += extra[1][ax] / extra[2] ** 2
            rhs[:-1] -= ws * steps[:, ax]
            rhs[1:] += ws * steps[:, ax]
            p[:, ax] = solve_banded((1, 1), ab, rhs)
        z = np.linalg.norm(p[:, :2] - anchor[:, :2], axis=1) / sa
        wa = G.huber_w(z, 2.0) / sa ** 2
        wa[no_anchor] = 0.0
    return p, sa


# ============================================================================= main
def build_parser():
    ap = argparse.ArgumentParser(description="Sliding-window pseudorange + OpenVO positioning")
    ap.add_argument("--ubx", default="dataGPS/gps1_COM23.ubx")
    ap.add_argument("--poses", default="results_test/MYVIDEO_FULL/openvo_kitti_nusc_av2_gt_heavy/model_ep-001/00.txt")
    ap.add_argument("--frames", choices=["ytb", "every"], default="ytb")
    ap.add_argument("--start-frame", type=int, default=0)
    ap.add_argument("--video", default="data/MyData/cam2.mp4")
    ap.add_argument("--img-motion", default=None, help="unused (accepted for scripts/drives.sh)")
    ap.add_argument("--sync", default="0:374115400,10000:375115400,20000:376115400,30000:377115400,40500:378165600")
    ap.add_argument("--lag", type=float, default=0.2, help="OpenVO time offset, s")
    ap.add_argument("--window", type=float, default=5.0, help="Window length, s")
    ap.add_argument("--window-epochs", type=int, default=0,
                    help="Window length as a number of GNSS epochs instead (overrides --window when > 0)")
    ap.add_argument("--systems", default="GREJC",
                    help="GNSS used (letters): G GPS, R GLONASS, E Galileo, J QZSS, C BeiDou; 'G' = GPS only as before")
    ap.add_argument("--iono", choices=("klob", "dual", "model"), default="klob",
                    help="ionosphere: klob = broadcast Klobuchar; dual = measured from the receiver's GPS L1 C/A + L2C "
                         "(causal carrier-smoothed geometry-free, scripts/iono_dual.py), Klobuchar where not available; model = a causal "
                         "local thin-shell model (gradients N-S, E-W) fitted to those measurements over the past 10 min")
    ap.add_argument("--iono-tau", type=float, default=120.0, help="--iono dual smoothing length, s")
    ap.add_argument("--elev-mask", type=float, default=10.0, help="deg")
    ap.add_argument("--cno-mask", type=float, default=20.0, help="dB-Hz")
    ap.add_argument("--sig-pr", type=float, default=0.5, help="Pseudorange noise scale, m (see gps_spp.pr_sigma)")
    ap.add_argument("--cauchy-c", type=float, default=3.0, help="Robust kernel width, in pseudorange sigmas")
    ap.add_argument("--sig-vo-abs", type=float, default=0.05, help="OpenVO step noise, m")
    ap.add_argument("--sig-vo-rel", type=float, default=0.05, help="OpenVO step noise, fraction of step")
    ap.add_argument("--sig-vo-yaw", type=float, default=0.5, help="OpenVO turn noise per step, deg")
    ap.add_argument("--vo-cauchy-c", type=float, default=3.0, help="Robust kernel width for OpenVO steps")
    ap.add_argument("--sig-up-abs", type=float, default=0.05, help="Height change noise per step, m")
    ap.add_argument("--sig-up-rel", type=float, default=0.05, help="Height change noise, fraction of step")
    ap.add_argument("--no-doppler", dest="use_doppler", action="store_false", help="Do not use Doppler")
    ap.add_argument("--no-vo", dest="use_vo", action="store_false", help="Do not use OpenVO (GNSS only)")
    ap.add_argument("--sig-dop-floor", type=float, default=0.05, help="Doppler range-rate noise floor, m/s")
    ap.add_argument("--sig-pv", type=float, default=0.1,
                    help="Position step vs mean velocity mismatch, m/s (trapezoid kinematics)")
    ap.add_argument("--sig-acc", type=float, default=3.0, help="Vehicle acceleration, m/s^2")
    ap.add_argument("--sig-clk", type=float, default=0.5,
                    help="Receiver clock step vs mean drift mismatch, m/s")
    ap.add_argument("--sig-drift", type=float, default=0.5, help="Receiver clock drift random walk, m/s/sqrt(s)")
    ap.add_argument("--sig-scale-prior", type=float, default=0.1, help="log-scale prior around drive calibration")
    ap.add_argument("--sig-yaw-bias", type=float, default=0.2,
                    help="OpenVO yaw-rate bias prior around the long-window estimate, deg/s")
    ap.add_argument("--sig-head-prior", type=float, default=5.0,
                    help="heading prior from the long-window OpenVO/SPP alignment, deg")
    ap.add_argument("--align-span", type=float, default=60.0, help="long alignment window, s")
    ap.add_argument("--scale-hold", type=float, default=0.0,
                    help="> 0: the OpenVO log-scale prior of every window is the previous window's estimate with this "
                         "sigma (a random walk), instead of the fixed --sig-scale-prior around the drive value; keeps "
                         "the scale learnt while GNSS was good when it is weak (without it the scale collapses: nothing "
                         "observes the speed and the acceleration factor shrinks it). e.g. 0.01")
    ap.add_argument("--yaw-bias-hold", type=float, default=0.02,
                    help="with --scale-hold: the same random walk for the OpenVO yaw-rate bias, deg/s per window")
    ap.add_argument("--yaw-gain-auto", action="store_true",
                    help="OpenVO turn-angle gain, learnt causally: in past turns (10 s, course change > 20 deg, > 3 m/s) "
                         "OpenVO's yaw change is compared with the change of the per-epoch Doppler velocity direction; "
                         "OpenVO's turns are divided by the median ratio so far (1 until 3 turns were seen)")
    ap.add_argument("--heading-hold", type=float, default=0.0,
                    help="with --scale-hold and no long prior: heading prior around the warm start (previous windows' "
                         "heading + OpenVO turns), deg for the whole window; > 0 stops a few satellites from "
                         "rotating the window freely (default 0 = the old loose 90 deg)")
    ap.add_argument("--combine", choices=["stitch", "median"], default="stitch",
                    help="stitch: anchors + steps from all windows, joined by least squares; "
                         "median: plain median over the windows holding each epoch")
    ap.add_argument("--sig-anchor-min", type=float, default=0.5,
                    help="stitch: floor of an epoch's anchor noise (spread between windows), m")
    ap.add_argument("--sig-step", type=float, default=0.03,
                    help="stitch: noise of the per-step motion agreed by the windows, m (+2%% of the step)")
    ap.add_argument("--iters", type=int, default=5, help="Gauss-Newton/IRLS iterations per window")
    ap.add_argument("--causal-history", type=float, default=20.0,
                    help="causal: history (s) over which the window solutions are stitched at every epoch; "
                         "0 = no stitching (epoch i = newest epoch of the window ending at i)")
    ap.add_argument("--nlos-check", action="store_true",
                    help="Code-minus-Doppler test per satellite (past data only): deviating pseudoranges get "
                         "sigma = sqrt(sigma^2 + dev^2); young arcs x --young-inflate")
    ap.add_argument("--young-inflate", type=float, default=3.0,
                    help="Pseudorange sigma factor on arcs younger than 5 s (no baseline to judge them yet)")
    ap.add_argument("--anchor-quality", action="store_true",
                    help="causal stitch: anchor sigma at least 0.5/2/5/15 m with >=6/5/4/<=3 clean strong satellites")
    ap.add_argument("--hold-good-anchor", action="store_true",
                    help="causal: keep the last good anchor (>= 5 clean satellites) and dead-reckon from it; "
                         "bad anchors count together as one measurement (needs --anchor-quality)")
    ap.add_argument("--good-anchor-sig", type=float, default=2.0, help="anchor-quality sigma counted as good, m")
    ap.add_argument("--gate-good", action="store_true",
                    help="hold-good-anchor: a good candidate must also lie within max(--good-gate-min, 3 sigma_DR) "
                         "of the dead-reckoned last good position")
    ap.add_argument("--good-gate-min", type=float, default=4.0, help="smallest acceptance gate, m")
    ap.add_argument("--good-accept-after", type=float, default=10.0,
                    help="accept GNSS again after its good candidates were rejected this many seconds in a row")
    ap.add_argument("--dr-drift", type=float, default=0.02,
                    help="dead-reckoning uncertainty growth, fraction of the distance travelled")
    ap.add_argument("--carry-prior", type=float, default=0.0,
                    help="sigma (m) of a prior tying the oldest epoch's position and clock to the earlier windows' "
                         "estimate (sliding-window marginalisation, keeps state across windows); 0 = off")
    ap.add_argument("--no-long-prior", action="store_true",
                    help="Drop the 60 s OpenVO/SPP alignment priors; heading, scale and yaw bias of OpenVO "
                         "come from each window (Doppler) only")
    ap.add_argument("--causal", action="store_true",
                    help="Real-time style: the window ENDS at each epoch, which takes that window's estimate "
                         "(only data up to its own time); no stitching")
    ap.add_argument("--outage", default="",
                    help="Simulated GNSS outages in video player time, e.g. '4:30-4:40,10:00-10:30': "
                         "pseudoranges and Doppler inside are dropped everywhere")
    ap.add_argument("--no-pr", default="",
                    help="Intervals in video player time, e.g. '4:30-4:50,7:19-8:53', where pseudoranges are not used "
                         "(Doppler + OpenVO only; per-epoch SPP is dropped there too)")
    ap.add_argument("--limit-at", default="",
                    help="Intervals in video player time, e.g. '28:34.5-29:32.5', where only the --limit-sats strongest "
                         "satellites (C/N0) of every epoch are kept (pseudorange and Doppler); per-epoch SPP is dropped there")
    ap.add_argument("--limit-sats", type=int, default=3, help="satellites kept per epoch inside --limit-at")
    ap.add_argument("--outage-gps", default="",
                    help="like --outage, in GPS time of week (s): 't0-t1,t0-t1' (pseudoranges AND Doppler dropped)")
    ap.add_argument("--limit-gps", default="", help="like --limit-at, in GPS time of week (s): 't0-t1,t0-t1'")
    ap.add_argument("--limit-ranks", default="",
                    help="Inside --limit-at keep these elevation ranks of each epoch instead of the strongest satellites, "
                         "1 = highest, e.g. '2,3' (overrides --limit-sats); epochs with fewer satellites keep what exists")
    ap.add_argument("--limit-order", choices=["elev", "cno", "quality"], default="elev",
                    help="what --limit-ranks ranks by: elevation or C/N0 (highest first), or quality = the pseudorange "
                         "sigma after --sat-select screening (smallest first)")
    ap.add_argument("--outage-auto", default="",
                    help="LEN:EVERY - an outage of LEN s every EVERY s, placed where GNSS is good "
                         "(>= 7 satellites, SPP everywhere) and the car moves (> 3 m/s)")
    ap.add_argument("--sat-select", default="",
                    help="Pseudorange screening without any reference, letters (sigma inflation, nothing is dropped): "
                         "c = C/N0 below the receiver's own C/N0-vs-elevation template (x2 per 6 dB beyond 3 dB), "
                         "p = sigma at least the receiver's prStdev, l = x2 without carrier lock, "
                         "t = OpenVO time-difference check (causal only; EXPERIMENTAL: made 23/10 worse, the accumulated "
                         "level drifts with OpenVO / clock prediction errors), e.g. 'cpl'")
    ap.add_argument("--cno-template", choices=("drive", "causal"), default="drive",
                    help="C/N0 template of --sat-select c: 'drive' = learned from the whole drive (non-causal), "
                         "'causal' = learned only from earlier measurements, refreshed every 10 s")
    ap.add_argument("--sat-relative", type=float, default=0.0,
                    help="> 0, with --sat-select: common-attenuation guard. In an epoch whose median inflation F "
                         "(sigma / model sigma) is above this, all satellites are weak together (overpass, trees), not "
                         "a few reflected: the inflation is rescaled so the median satellite gets exactly this factor, "
                         "and --hard-cut uses F / median F. Epochs with a lower median are unchanged")
    ap.add_argument("--atten-detect", action="store_true",
                    help="with --sat-relative: apply the relative rule only in common-attenuation EVENTS: at least "
                         "--atten-frac of the satellites (>= 4) have C/N0 --atten-drop dB or more below their own level of "
                         "the past 30 s (80th percentile; past data only). An overpass weakens every direction at once, "
                         "a street canyon leaves the satellites along the street strong")
    ap.add_argument("--atten-drop", type=float, default=6.0, help="dB below the satellite's own recent level")
    ap.add_argument("--atten-frac", type=float, default=0.75, help="share of satellites that must have dropped")
    ap.add_argument("--td-tau", type=float, default=30.0, help="t: memory of the accumulated time-difference level, s")
    ap.add_argument("--td-k", type=float, default=2.0,
                    help="t: time-difference residuals below this many robust sigmas are ignored")
    ap.add_argument("--sat-exclude", action="store_true",
                    help="causal: satellite exclusion by solution separation. After each window is solved, it is solved "
                         "again without each satellite; if dropping one moves the newest horizontal position more than "
                         "the covariances allow (chi2, 2 dof), the worst one is excluded (pseudoranges only, Doppler "
                         "kept) and the test repeats. Did NOT help on 23/10 (consistent NLOS groups, weaker geometry); "
                         "prefer --hard-cut 2 --cut-max-hdop 2")
    ap.add_argument("--ss-thr", type=float, default=9.21, help="solution-separation chi2 threshold (9.21 = 1 %%, 2 dof)")
    ap.add_argument("--ss-min-sats", type=int, default=3, help="never exclude below this many satellites")
    ap.add_argument("--ss-hold", type=float, default=10.0, help="an excluded satellite stays out this many seconds")
    ap.add_argument("--ss-min-shift", type=float, default=3.0,
                    help="exclude only if dropping the satellite moves the newest horizontal position at least this much, m")
    ap.add_argument("--sat-ransac", type=int, default=0,
                    help="causal: > 0 = RANSAC satellite selection instead of solution separation: every set of this "
                         "many satellites is solved with OpenVO over the window, the set whose solution most satellites "
                         "agree with (median |pseudorange residual| < max(--ransac-thr, 3 sigma)) wins, the rest are "
                         "excluded for --ss-hold s; nothing is excluded when fewer than --ss-min-sats agree")
    ap.add_argument("--ransac-thr", type=float, default=5.0, help="RANSAC inlier threshold, m")
    ap.add_argument("--ransac-sigma", action="store_true",
                    help="RANSAC threshold at least 3 x the satellite's sigma (default: the fixed --ransac-thr only; with "
                         "--sat-select the inflated sigmas make every satellite an inlier)")
    ap.add_argument("--hard-cut", type=float, default=0.0,
                    help="> 0, with --sat-select c/p/l: drop a pseudorange (Doppler kept) whose sigma was inflated this "
                         "many times or more by the screening, except that every epoch keeps at least --cut-min-sats "
                         "satellites (the least inflated ones)")
    ap.add_argument("--cut-min-sats", type=int, default=4, help="--hard-cut never leaves an epoch with fewer satellites")
    ap.add_argument("--baseline-mask", choices=["", "kubo", "raim"], default="",
                    help="comparison baselines (scripts/baselines.py): drop the pseudoranges excluded by Kubo et al. 2020 "
                         "(elevation-wise C/N0 threshold + residual exclusion) or by classical RAIM/FDE; Doppler kept")
    ap.add_argument("--cut-max-hdop", type=float, default=0.0,
                    help="> 0: --hard-cut also gives back the least inflated dropped satellites until the epoch's HDOP "
                         "(position + clock, kept satellites) is at most this (clean satellites in a street canyon "
                         "often lie along the street only)")
    ap.add_argument("--ss-raw-cov", action="store_true",
                    help="use the formal covariance as is (default: scaled by the window's a-posteriori variance factor)")
    ap.add_argument("--out", default="results_test/SPP_VO")
    return ap

def prepare(args):
    """Corrected pseudoranges, per-epoch SPP, OpenVO motion, all at the GNSS epochs in the OpenVO span."""
    t_start = time.time()
    # ---------------------------------------------------------------- GNSS: corrections + per-epoch SPP
    obs, eph, ion = read_raw(args.ubx, cache_dir=os.path.join(args.out, "cache"), systems=args.systems)
    pvt = read_nav_pvt(args.ubx, spp_only=False)
    if args.iono in ("dual", "model"):
        obs["iono_mode"] = args.iono
        from iono_dual import causal_iono, read_l2
        obs["iono_l1"] = causal_iono(obs, read_l2(args.ubx, os.path.join(args.out, "cache")), tau=args.iono_tau)
        g = obs["prn"] // 100 == 0
        print(f"Ionosphere from L1/L2C on {np.isfinite(obs['iono_l1'][g]).mean() * 100:.1f}% of GPS pseudoranges "
              f"(median L1 delay {np.nanmedian(obs['iono_l1']):.2f} m incl. biases), Klobuchar on the rest")
    per_sys = ", ".join(f"{k} {v}" for k, v in zip(*np.unique([sat_name(s)[0] for s in obs["prn"]], return_counts=True)))
    print(f"RAWX: {len(obs['t'])} epochs, {len(obs['pr'])} L1 pseudoranges ({per_sys}), "
          f"ephemerides {eph.count()}, Klobuchar {'ok' if np.isfinite(ion).all() else 'missing'}")
    x0 = G.llh2ecef([[np.radians(pvt["lat"][0]), np.radians(pvt["lon"][0]), pvt["h_msl"][0]]])[0]
    n_all = len(obs["t"])
    ii = np.arange(n_all)
    S = G.solve_spp(obs, eph, ion, x0, args.elev_mask, args.cno_mask, args.sig_pr, args.cauchy_c)
    Cr, use, m, sig_all, spp, clk, good, rx = (S[k] for k in ("Cr", "use", "m", "sig", "spp", "clk", "good", "rx"))
    sat, rho, el = Cr["sat"], Cr["rho"], Cr["el"]
    clk_i = np.interp(ii, ii[good], clk[good])
    sigd_all = G.dop_sigma(np.nan_to_num(el, nan=0.5), obs["dopstd"], args.sig_dop_floor, obs["lam"])
    clean_all = np.ones(len(rho), bool)
    if args.nlos_check:
        # code-minus-Doppler per satellite (past data only): the detected deviation is treated as extra
        # pseudorange error, sigma -> sqrt(sigma^2 + dev^2); freshly (re)acquired arcs cannot be judged yet
        _, dev, _, young = G.code_minus_doppler(obs, sig_all)
        sig_all = np.sqrt(sig_all ** 2 + dev ** 2) * np.where(young, args.young_inflate, 1.0)
        thr = np.maximum(3.0, 2.5 * G.pr_sigma(np.nan_to_num(el, nan=0.5), obs["cno"], args.sig_pr))
        clean_all = ~young & (np.abs(dev) < thr) & (obs["cno"] >= 35) & (np.nan_to_num(el) > np.radians(15))
        print(f"Code-minus-Doppler check: {np.mean(np.abs(dev) >= thr) * 100:.1f}% of pseudoranges deviate, "
              f"{young.mean() * 100:.1f}% on young arcs, {clean_all.mean() * 100:.1f}% clean")
    sig_model = sig_all.copy()
    cut_fac = np.ones(len(sig_all))
    if set(args.sat_select) & set("cpl"):
        # tier 1, per measurement, from the receiver's own data only
        f = np.ones(len(sig_all))
        if "c" in args.sat_select:          # C/N0 deficit vs this receiver's template (NLOS / diffraction)
            f *= 10 ** (np.maximum(0.0, np.nan_to_num((G.cno_template_causal(obs, el, use) if args.cno_template == "causal" else G.cno_template(obs, el, use)) - obs["cno"]) - 3.0) / 20.0)
        if "l" in args.sat_select:          # carrier not locked: unstable tracking
            f *= np.where(obs["lock"] < 1.0, 2.0, 1.0)
        sig_all = sig_all * f
        if "p" in args.sat_select:          # the receiver's own pseudorange noise estimate
            sig_all = np.maximum(sig_all, obs["prstd"])
        cut_fac = sig_all / sig_model                       # what --hard-cut compares with its threshold
        if args.sat_relative > 0:
            # common attenuation: when the median satellite of an epoch is inflated more than sat_relative, judge
            # each satellite relative to the others (a few bad ones vs all weak together)
            fac = sig_all / sig_model
            n_rel = 0
            event = None
            if args.atten_detect:
                # per satellite: C/N0 minus its own 80th percentile over the past 30 s (excluding now)
                tm = obs["t"][obs["ep"]]
                drop_ = np.full(len(tm), np.nan)
                for p_ in np.unique(obs["prn"]):
                    ii = np.where(obs["prn"] == p_)[0]
                    ii = ii[np.argsort(tm[ii], kind="stable")]
                    lo_ = np.searchsorted(tm[ii], tm[ii] - 30.0)
                    for k_, i_ in enumerate(ii):
                        if k_ - lo_[k_] >= 5:
                            drop_[i_] = np.percentile(obs["cno"][ii[lo_[k_]:k_]], 80) - obs["cno"][i_]
                event = np.zeros(n_all, bool)
                for g in np.unique(obs["ep"][use]):
                    d_ = drop_[use & (obs["ep"] == g)]
                    d_ = d_[np.isfinite(d_)]
                    event[g] = len(d_) >= 4 and np.mean(d_ >= args.atten_drop) >= args.atten_frac
                print(f"Common-attenuation events: {event.sum()} epochs")
            for g in np.unique(obs["ep"][use]):
                mm = np.where(use & (obs["ep"] == g))[0]
                med = float(np.median(fac[mm]))
                if med > args.sat_relative and (event is None or event[g]):
                    sig_all[mm] = sig_model[mm] * np.maximum(1.0, fac[mm] / med * args.sat_relative)
                    cut_fac[mm] = fac[mm] / med
                    n_rel += 1
            print(f"Common-attenuation guard: {n_rel} epochs judged relative (median inflation > {args.sat_relative:g})")
        if "d" in args.sat_select:          # the same inflation on the Doppler of the satellite
            sigd_all = sigd_all * (sig_all / sig_model)
        print(f"Screening (tier 1, '{args.sat_select}'): sigma x2 or more on {np.mean((sig_all / sig_model)[use] >= 2) * 100:.1f}% "
              f"of the pseudoranges")
    hard_drop = np.zeros(len(sig_all), bool)
    if args.hard_cut > 0:
        # tier 1 as a hard decision: drop strongly inflated pseudoranges, keeping the best few of every epoch
        fac = cut_fac
        for g in np.unique(obs["ep"][use]):
            mm = np.where(use & (obs["ep"] == g))[0]
            bad_ = fac[mm] >= args.hard_cut
            if (~bad_).sum() < args.cut_min_sats:            # too few left: keep the least inflated
                keep_ = mm[np.argsort(fac[mm], kind="stable")[:args.cut_min_sats]]
                bad_ = ~np.isin(mm, keep_)
            if args.cut_max_hdop > 0 and bad_.any():
                elm, azm = el[mm], Cr["az"][mm]
                Hm = np.column_stack([-np.cos(elm) * np.sin(azm), -np.cos(elm) * np.cos(azm), -np.sin(elm), np.ones(len(mm))])
                order_ = np.argsort(fac[mm], kind="stable")
                for k_ in order_:                             # give back the least inflated until HDOP is fine
                    Hk = Hm[~bad_]
                    if len(Hk) >= 4:
                        Q = np.linalg.pinv(Hk.T @ Hk)
                        if np.sqrt(Q[0, 0] + Q[1, 1]) <= args.cut_max_hdop:
                            break
                    bad_[k_] = False
            hard_drop[mm[bad_]] = True
        print(f"Hard cut (sigma x{args.hard_cut:g} or more, >= {args.cut_min_sats} kept per epoch): "
              f"{hard_drop[use].mean() * 100:.1f}% of the pseudoranges dropped")
    if args.baseline_mask:
        import baselines as BL
        if args.baseline_mask == "kubo":
            enu_R = G.LocalFrame(rx[np.argmax(good)]).R
            bmask = BL.kubo_mask(obs, Cr, use, rx, enu_R)
        else:
            bmask = BL.raim_mask(obs, Cr, use, rx, sig_model)
        hard_drop |= bmask
        print(f"Baseline '{args.baseline_mask}': {bmask[use].mean() * 100:.1f}% of the pseudoranges dropped")
    if "t" in args.sat_select and not args.causal:
        raise SystemExit("--sat-select t needs --causal (it uses the previous epoch's solution)")
    los = sat - rx[obs["ep"]]
    vel, drift, _ = G.velocity_epochs(obs["ep"][m], (los / np.linalg.norm(los, axis=1)[:, None])[m],
                                      Cr["vsat"][m], Cr["rr"][m], sigd_all[m], n_all, args.cauchy_c)

    # ---------------------------------------------------------------- restrict to the OpenVO span
    t_all = obs["t"]
    _, _, (tv0, tv1), _ = load_vo(args, t_all[:2])
    keep = np.where((t_all >= tv0) & (t_all <= tv1))[0]
    t = t_all[keep]
    n = len(t)
    d_vo, dyaw, _, (sf, sit) = load_vo(args, t)
    F = G.LocalFrame(rx[keep[0]])
    try:
        player_fps = cv2.VideoCapture(args.video).get(cv2.CAP_PROP_FPS) or np.nan
    except cv2.error:
        player_fps = np.nan

    # ---------------------------------------------------------------- simulated GNSS outages
    nsat_all = np.bincount(obs["ep"][use], minlength=n_all)[keep]
    speed_all = np.linalg.norm(vel[keep], axis=1)
    outages = []
    for part in filter(None, args.outage.split(",")):                     # video time -> GPS time
        v0, v1 = (parse_clock(x) for x in part.split("-"))
        outages.append(tuple(np.interp(v * player_fps, sf, sit) / 1000.0 + args.lag for v in (v0, v1)))
    for part in filter(None, args.outage_gps.split(",")):                 # already GPS time
        outages.append(tuple(float(x) for x in part.split("-")))
    if args.outage_auto:
        ln, every = (float(x) for x in args.outage_auto.split(":"))
        c = t[0] + 60.0
        while c + ln < t[-1] - 60.0:
            for shift in np.arange(0.0, every - ln, 5.0):                 # first good slot in this period
                k = (t >= c + shift) & (t < c + shift + ln)
                if (k.sum() > 0.7 * ln * 5 and good[keep][k].all() and np.median(nsat_all[k]) >= 7
                        and np.nan_to_num(speed_all[k]).min() > 3.0):
                    outages.append((c + shift, c + shift + ln))
                    break
            c += every
    off = np.zeros(n, bool)
    for a_, b_ in outages:
        off |= (t >= a_) & (t < b_)
    if outages:
        print(f"Simulated GNSS outages: {len(outages)} ({off.sum() / 5:.0f} s in total)")
    off_all = np.zeros(n_all, bool)
    off_all[keep] = off
    # pseudorange-free intervals: Doppler + OpenVO only (no absolute position from GNSS inside)
    no_pr = np.zeros(n, bool)
    for part in filter(None, args.no_pr.split(",")):
        v0, v1 = (parse_clock(x) for x in part.split("-"))
        a_, b_ = (np.interp(v * player_fps, sf, sit) / 1000.0 + args.lag for v in (v0, v1))
        no_pr |= (t >= a_) & (t < b_)
    if no_pr.any():
        print(f"Pseudorange-free intervals (Doppler + OpenVO only): {no_pr.sum() / 5:.0f} s")
    no_pr_all = np.zeros(n_all, bool)
    no_pr_all[keep] = no_pr

    # satellite-limited intervals: keep only the --limit-sats strongest (C/N0) satellites of each epoch
    # (pseudorange AND Doppler of the others are dropped, as if the receiver tracked only those)
    lim = np.zeros(n, bool)
    for part in filter(None, args.limit_at.split(",")):
        v0, v1 = (parse_clock(x) for x in part.split("-"))
        a_, b_ = (np.interp(v * player_fps, sf, sit) / 1000.0 + args.lag for v in (v0, v1))
        lim |= (t >= a_) & (t < b_)
    for part in filter(None, args.limit_gps.split(",")):
        a_, b_ = (float(x) for x in part.split("-"))
        lim |= (t >= a_) & (t < b_)
    lim_all = np.zeros(n_all, bool)
    lim_all[keep] = lim
    drop = np.zeros(len(use), bool)
    lim_prn, lim_geo = {}, {}
    ranks = [int(r) - 1 for r in args.limit_ranks.split(",") if r]
    if ranks:
        args.limit_sats = len(ranks)
    if lim.any():
        cand = use & lim_all[obs["ep"]]
        for g in np.unique(obs["ep"][cand]):
            mm = np.where(cand & (obs["ep"] == g))[0]
            if ranks:
                key_ = {"elev": -el, "cno": -obs["cno"], "quality": sig_all}[args.limit_order]
                mm = mm[np.argsort(key_[mm], kind="stable")]
                kept_m = mm[[r for r in ranks if r < len(mm)]]
            else:
                mm = mm[np.argsort(-obs["cno"][mm], kind="stable")]
                kept_m = mm[:args.limit_sats]
            drop[mm] = True
            drop[kept_m] = False
            lim_prn[int(g)] = [sat_name(p_) for p_ in obs["prn"][kept_m]]
            lim_geo[int(g)] = [f"{np.degrees(el[m_]):.1f}/{np.degrees(Cr['az'][m_]):.1f}" for m_ in kept_m]
        kept = np.bincount(obs["ep"][cand & ~drop], minlength=n_all)[keep][lim]
        rule = f"{dict(elev='elevation', cno='C/N0', quality='screened sigma')[args.limit_order]} ranks {args.limit_ranks}" if ranks else "strongest C/N0"
        print(f"Satellite-limited intervals: {lim.sum()} epochs, at most {args.limit_sats} satellites kept "
              f"({rule}); kept per epoch: " + ", ".join(f"{k}: {np.sum(kept == k)}" for k in np.unique(kept)))

    yaw_gain = np.ones(n)
    if args.yaw_gain_auto:
        # OpenVO over/under-rotates by a roughly constant factor (camera intrinsics): learn it from past turns,
        # with the direction of the per-epoch Doppler velocity as the reference (no RTK)
        venu = vel[keep] @ F.R.T
        vspd = np.hypot(venu[:, 0], venu[:, 1])
        okv = np.isfinite(venu[:, 0]) & (vspd > 3.0) & ~off & ~lim
        vcrs = np.arctan2(venu[:, 0], venu[:, 1])
        psi = np.concatenate([[0.0], np.cumsum(dyaw)])
        rt, rv = [], []
        for k_ in range(n):
            i_ = np.searchsorted(t, t[k_] - 10.0)
            if okv[i_] and okv[k_] and k_ - i_ >= 5:
                dc = np.angle(np.exp(1j * (vcrs[k_] - vcrs[i_])))
                if abs(dc) > np.radians(20):
                    rt.append(t[k_])
                    rv.append((psi[k_] - psi[i_]) / dc)
        rt, rv = np.array(rt), np.array(rv)
        for k_ in range(n):
            past = rv[rt <= t[k_]]
            past = past[(past > 0.3) & (past < 3.0)]
            if len(past) >= 3:
                yaw_gain[k_] = np.median(past)
        dyaw = dyaw / yaw_gain[:-1]
        print(f"OpenVO turn gain (causal, from {len(rv)} turn windows): final {yaw_gain[-1]:.2f}, "
              f"median over the drive {np.median(yaw_gain):.2f}")
    sel = use & np.isin(obs["ep"], keep) & ~off_all[obs["ep"]] & ~drop
    remap = -np.ones(n_all, int)
    remap[keep] = np.arange(n)
    ep = remap[obs["ep"][sel]]
    D = dict(ep=ep, sat=F.to_enu(sat[sel]), rho=rho[sel], sig=sig_all[sel], d_vo=d_vo, dyaw=dyaw, t=t, clean=clean_all[sel],
             pr_on=~no_pr_all[obs["ep"][sel]] & ~hard_drop[sel],
             vsat=Cr["vsat"][sel] @ F.R.T, rr=Cr["rr"][sel], sigd=sigd_all[sel])
    D["prn"], D["sig_model"] = obs["prn"][sel], sig_model[sel]
    D["order"] = np.argsort(ep, kind="stable")
    D["bounds"] = np.searchsorted(ep[D["order"]], np.arange(n + 1))
    prn_sel = obs["prn"][sel]
    nsat = np.diff(D["bounds"])
    # satellites available per epoch (before --limit-at drops; simulated outages count as none), for track.csv
    avail_m = use & np.isin(obs["ep"], keep) & ~off_all[obs["ep"]]
    nsat_avail = np.bincount(remap[obs["ep"][avail_m]], minlength=n)
    # median C/N0 of the available pseudoranges per epoch (before any screening): environment descriptor
    cno_med = np.full(n, np.nan)
    _ea, _ca = remap[obs["ep"][avail_m]], obs["cno"][avail_m]
    _o = np.argsort(_ea, kind="stable")
    _b = np.searchsorted(_ea[_o], np.arange(n + 1))
    for _g in range(n):
        if _b[_g + 1] > _b[_g]:
            cno_med[_g] = np.median(_ca[_o][_b[_g]:_b[_g + 1]])

    spp_ok = good[keep] & ~off & ~no_pr & ~lim
    spp_enu = np.full((n, 3), np.nan)
    spp_enu[spp_ok] = F.to_enu(spp[keep][spp_ok])
    rx_enu = F.to_enu(rx[keep])
    vok = np.isfinite(vel[keep, 0]) & ~off & ~lim            # per-epoch Doppler velocity: initial values
    if args.causal:                                          # hold the last value (no future data)
        src = np.maximum.accumulate(np.where(vok, np.arange(n), -1))
        src[src < 0] = np.argmax(vok)
        vel_init, drift_init = vel[keep][src] @ F.R.T, drift[keep][src]
    else:
        vel_init = np.column_stack([np.interp(t, t[vok], (vel[keep][vok] @ F.R.T)[:, j]) for j in range(3)])
        drift_init = np.interp(t, t[vok], drift[keep][vok])
    print(f"Window span: {n} epochs, {t[-1] - t[0]:.0f} s; per-epoch SPP solved {spp_ok.mean() * 100:.1f}%")

    if args.no_long_prior:
        # no 60 s alignment: heading, scale and yaw-rate bias of OpenVO come from the window itself
        # (Doppler velocity); only weak regularising priors remain (heading: around the warm start)
        D["h_prior"], D["logk"], D["omega"] = np.full(n, np.nan), np.zeros(n), np.zeros(n)
        args.sig_scale_prior = max(args.sig_scale_prior, 1.0)
        args.sig_yaw_bias = max(args.sig_yaw_bias, 1.0)
        k_global, s0 = 1.0, 0.0
        print("No long-window prior: OpenVO heading / scale / yaw bias from each window only")
    else:
        D["h_prior"], D["logk"], D["omega"], aligned, k_global = align_long(
            t, rx_enu[:, :2], spp_ok, d_vo, dyaw, args.align_span, causal=args.causal)
        s0 = D["logk"][0] if args.causal else np.log(k_global)
        print(f"OpenVO scale vs SPP: k = {k_global:.3f}; long-window alignment covers {aligned.mean() * 100:.0f}% of epochs")

    return SimpleNamespace(**locals())


def run_windows(P, args, stop=None):
    """Solve every sliding window (or the first `stop` of them) and combine per epoch."""
    t, n, D, d_vo, dyaw, s0 = P.t, P.n, P.D, P.d_vo, P.dyaw, P.s0
    ep, rx_enu, clk_i, keep, t_start = P.ep, P.rx_enu, P.clk_i, P.keep, P.t_start
    vel_init, drift_init = P.vel_init, P.drift_init
    # ---------------------------------------------------------------- sliding windows
    if args.window_epochs > 0:                              # window = a fixed number of epochs
        win_end = np.minimum(np.arange(n) + args.window_epochs, n)
    else:                                                   # window = all epochs within --window seconds
        win_end = np.searchsorted(t, t + args.window)       # window N = epochs N .. win_end[N]-1
    n_restart = 0

    # SPP-leak patch: rx_enu / clk_i come from SPP solved on ALL epochs, before outages are applied. Inside a
    # simulated outage, hold the last pre-outage epoch instead (as vel_init / drift_init already do).
    _src = np.maximum.accumulate(np.where(~P.off, np.arange(n), -1))
    _src[_src < 0] = 0

    def fresh(g):
        """Initial state of epoch g from per-epoch SPP and Doppler (no memory)."""
        h = D["h_prior"][g] if np.isfinite(D["h_prior"][g]) else np.arctan2(vel_init[g, 0], vel_init[g, 1])
        q = _src[g]
        return [*rx_enu[q], clk_i[keep[q]], h, *vel_init[g], drift_init[g]]

    est = np.full((n, NS), np.nan)                          # latest estimate (warm start)
    td_L, td_on = {}, "t" in args.sat_select and args.causal
    ss_until, excl_out = {}, [""] * n                       # --sat-exclude: satellite -> excluded until (GPS time)

    rs = dict(until=-np.inf, excl=set())

    def ransac(W, x, w, t_now):
        """RANSAC over satellites on a solved window; returns the (re)solved state and weights."""
        from itertools import combinations
        on0 = W.pr_on.copy()
        cnt = {int(p_): int(np.sum(on0 & (W.prn == p_))) for p_ in np.unique(W.prn[on0])}
        live = [p_ for p_, c_ in cnt.items() if c_ >= 3]
        if rs["until"] <= t_now and len(live) > args.ss_min_sats:
            best, best_key = None, (-1, 0.0)
            for trip in combinations(live, args.sat_ransac):
                W.pr_on = on0 & np.isin(W.prn, trip)
                x2, *_ = W.solve(x.copy(), 3, keep_prior=True)
                if not np.isfinite(x2).all():
                    continue
                res = np.abs(W.pr_resid(x2))
                inl, cost = [], 0.0
                for p_ in live:
                    mm = on0 & (W.prn == p_)
                    med = float(np.median(res[mm]))
                    thr = max(args.ransac_thr, 3 * float(np.median(W.sig[mm]))) if args.ransac_sigma else args.ransac_thr
                    cost += min(med, thr)
                    if med < thr:
                        inl.append(p_)
                key = (len(inl), -cost)
                if key > best_key:
                    best, best_key = inl, key
            W.pr_on = on0
            rs["excl"] = set(live) - set(best) if best is not None and len(best) >= args.ss_min_sats else set()
            rs["until"] = t_now + args.ss_hold
        if rs["excl"]:
            W.pr_on = on0 & ~np.isin(W.prn, list(rs["excl"]))
            x, *w = W.solve(x, args.iters, keep_prior=True)
        return x, w

    def exclude(W, x, w, t_now):
        """Solution-separation exclusion on a solved window; returns the (re)solved state and weights."""
        for p_ in [p_ for p_, u_ in ss_until.items() if u_ > t_now]:     # still on hold
            W.pr_on &= W.prn != p_
        if (W.pr_on & (W.prn == W.prn)).sum() < len(W.pr_on):
            x, *w = W.solve(x, args.iters, keep_prior=True)
        i = NS * (W.M - 1)
        while True:
            live = np.unique(W.prn[W.pr_on & (W.mloc == W.M - 1)])
            if len(live) <= args.ss_min_sats:
                break
            P0, s0 = W.cov_newest(x, *w)
            vf = 1.0 if args.ss_raw_cov else max(1.0, s0)
            on0, worst, Tw = W.pr_on.copy(), None, args.ss_thr
            for p_ in live:
                W.pr_on = on0 & (W.prn != p_)
                x2, *w2 = W.solve(x.copy(), 3, keep_prior=True)
                d = x2[i:i + 2] - x[i:i + 2]
                C = (W.cov_newest(x2, *w2)[0] - P0) * vf + 0.01 * np.eye(2)
                ok_ = np.isfinite(d).all() and np.hypot(*d) >= args.ss_min_shift
                T = float(d @ np.linalg.solve(C, d)) if ok_ else 0.0
                if T > Tw:
                    worst, Tw = p_, T
            W.pr_on = on0
            if worst is None:
                break
            W.pr_on &= W.prn != worst
            ss_until[int(worst)] = t_now + args.ss_hold
            x, *w = W.solve(x, args.iters, keep_prior=True)
        return x, w

    def td_check(j):
        """Tier 2: OpenVO time-difference check of epoch j's pseudoranges against epoch j-1, before the window
        ending at j is solved. Predicted range change from the previous solution's position, heading and OpenVO
        scale; clock change = median over the satellites (>= 4) or the estimated drift. Residuals beyond
        td_k robust sigmas accumulate per satellite (memory td_tau); sigma -> sqrt(sigma^2 + level^2)."""
        x = est[j - 1]
        if not np.isfinite(x).all():
            return
        cur = D["order"][D["bounds"][j]:D["bounds"][j + 1]]
        prv = D["order"][D["bounds"][j - 1]:D["bounds"][j]]
        pm = {int(p_): i for p_, i in zip(D["prn"][prv], prv)}
        for p_ in [p_ for p_ in td_L if p_ not in pm]:     # arc broken: forget
            del td_L[p_]
        pair = np.array([(i, pm[int(p_)]) for p_, i in zip(D["prn"][cur], cur) if int(p_) in pm], int).reshape(-1, 2)
        if not len(pair):
            return
        ci, pi = pair.T
        dt_ = t[j] - t[j - 1]
        if args.use_vo:
            r_, f_ = d_vo[j - 1] * np.exp(s_ws)
            dp = np.array([f_ * np.sin(x[H]) + r_ * np.cos(x[H]), f_ * np.cos(x[H]) - r_ * np.sin(x[H]), 0.0])
        else:
            dp = x[V:V + 3] * dt_
        y = (D["rho"][ci] - D["rho"][pi]) - (np.linalg.norm(x[:3] + dp - D["sat"][ci], axis=1)
                                             - np.linalg.norm(x[:3] - D["sat"][pi], axis=1))
        r = y - (np.median(y) if len(y) >= 4 else x[DR] * dt_)
        s_r = max(0.5, 1.4826 * np.median(np.abs(r - np.median(r)))) if len(r) >= 4 else 1.0
        lam = np.exp(-dt_ / args.td_tau)
        for i, ri in zip(ci, r):
            p_ = int(D["prn"][i])
            td_L[p_] = td_L.get(p_, 0.0) * lam + np.sign(ri) * max(0.0, abs(ri) - args.td_k * s_r)
            D["sig"][i] = np.hypot(D["sig"][i], td_L[p_])

    Mmax = int((win_end - np.arange(n)).max())
    sol = np.full((n, Mmax, 11), np.nan)                    # every window's solution: E N U b cos(h) sin(h) s v d
    w_pr_sum, w_pr_cnt = np.zeros(len(ep)), np.zeros(len(ep))
    w_dop_sum = np.zeros(len(ep))
    sol_anchor = np.full((n, Mmax, 3), np.nan)
    w_vo_sum, w_vo_cnt = np.zeros(max(n - 1, 0)), np.zeros(max(n - 1, 0))

    # first window: heading from the long alignment, velocity and clock drift from per-epoch Doppler
    h_init = D["h_prior"][0] if np.isfinite(D["h_prior"][0]) else np.arctan2(vel_init[0, 0], vel_init[0, 1])
    est[0] = [*rx_enu[0], clk_i[keep[0]], h_init, *vel_init[0], drift_init[0]]
    s_ws, wb_ws = s0, D["omega"][0]

    if args.causal:                                         # window ending at j: epochs in (t_j - W, t_j]
        if args.window_epochs > 0:
            starts = np.maximum(np.arange(n) - args.window_epochs + 1, 0)
        else:
            starts = np.searchsorted(t, t - args.window, side="right")
        ranges = [(starts[j], j + 1) for j in range(n)]
        out = np.full((n, NS), np.nan)
        out_s = np.full(n, np.nan)
        solC = np.full((n, Mmax, 3), np.nan)                # epoch i in the window ending k epochs later
        solC_anchor = np.full((n, Mmax, 3), np.nan)
        solC_q = np.full((n, Mmax), np.nan)                 # anchor-quality sigma of each window
        dr, path = np.zeros((n, 3)), np.zeros(n)            # dead-reckoned track and distance (causal)
        last_good, good_pos, rej_since = -1, None, None
        q_store, good_store = np.full(n, np.nan), np.zeros(n, bool)   # frozen per-epoch anchor verdicts
        dbg, dbg2 = [], []                                  # gate / stitch decisions (debugging)
        sig_anchor = np.full(n, np.nan)
        hist = int(np.median(np.arange(n) - np.searchsorted(t, t - args.causal_history)))  # epochs (0 = no stitch)
    else:
        ranges = [(N, win_end[N]) for N in range(n)]

    windows = []
    for wi, (N, b) in enumerate(ranges[:stop]):
        if td_on and b - 1 >= 1:
            td_check(b - 1)
        W = Window(D, N, b, args)
        W.carry = wi > 0 and bool(np.isfinite(est[N]).all())   # epoch N already estimated by earlier windows
        if args.scale_hold > 0 and wi > 0:                  # random walk from the previous window's estimate
            W.s0, W.sig_s = s_ws, args.scale_hold
            W.w0, W.sig_w = wb_ws, np.radians(args.yaw_bias_hold)
        # warm start: previous estimates, new epochs extrapolated with OpenVO (or velocity) from the epoch
        # before them -- also the FIRST epoch of the window, which is new when a receiver gap is longer
        # than the window
        X = est[N:b].copy()
        for l in range(b - N):
            if not np.isnan(X[l, 0]):
                continue
            g = N + l
            prev = X[l - 1] if l > 0 else (est[g - 1] if g > 0 and np.isfinite(est[g - 1]).all() else None)
            if prev is None:
                X[l] = fresh(g)
                continue
            hh, dt_ = prev[H], t[g] - t[g - 1]
            if args.use_vo:
                r_, f_ = d_vo[g - 1] * np.exp(s_ws)
                dp = [f_ * np.sin(hh) + r_ * np.cos(hh), f_ * np.cos(hh) - r_ * np.sin(hh), 0.0]
            else:
                dp = prev[V:V + 3] * dt_
            X[l] = [prev[0] + dp[0], prev[1] + dp[1], prev[2] + dp[2], prev[B] + prev[DR] * dt_,
                    hh + dyaw[g - 1] + wb_ws * dt_, *vel_init[g], drift_init[g]]
        x = np.concatenate([X.ravel(), [s_ws, wb_ws]])
        x, w_pr, w_dop, w_vo = W.solve(x, iters=args.iters * (3 if wi == 0 else 1))
        if not np.isfinite(x).all():
            # safety net: restart this window from SPP / Doppler; if it still fails, keep that start
            # (never let NaN reach the next windows through the warm start)
            n_restart += 1
            X0_ = np.array([fresh(g) for g in range(N, b)])
            x = np.concatenate([X0_.ravel(), [s0, 0.0]])
            x, w_pr, w_dop, w_vo = W.solve(x, iters=args.iters * 3)
            if not np.isfinite(x).all():
                x = np.concatenate([X0_.ravel(), [s0, 0.0]])
                w_pr, w_dop, w_vo = np.ones(len(W.rho)), np.ones(len(W.rho)), np.ones(max(W.M - 1, 0))
        if args.sat_exclude and args.causal and W.has_gnss:
            x, (w_pr, w_dop, w_vo) = (ransac if args.sat_ransac else exclude)(W, x, (w_pr, w_dop, w_vo), t[b - 1])
            gone = sorted(set(W.prn[~W.pr_on & (W.mloc == W.M - 1)]))
            excl_out[b - 1] = " ".join(sat_name(p_) for p_ in gone)
        Xs, s_ws, wb_ws = W.unpack(x)
        est[N:b] = Xs
        if stop is not None:
            windows.append((W, x))
        if args.causal:                                     # output = newest epoch of the window
            out[b - 1], out_s[b - 1] = Xs[-1], s_ws
            rows = np.arange(N, b)
            k_ = (b - 1) - rows                             # slot = how many epochs before the window end
            solC[rows, k_] = Xs[:, :3]
            if W.has_gnss:
                solC_anchor[rows, k_] = Xs[:, :3]
                solC_q[rows, k_] = W.anchor_sig if args.anchor_quality else 0.0
            j_ = b - 1                                      # dead-reckoning chain from the in-window steps
            if j_ > 0:
                step_ = Xs[-1, :3] - Xs[-2, :3] if W.M > 1 else np.zeros(3)
                dr[j_], path[j_] = dr[j_ - 1] + step_, path[j_ - 1] + np.hypot(*step_[:2])
            h0 = max(0, b - hist)                           # causal stitch over the recent history only
            if b - h0 >= 2:
                prior = (out[h0, :3], args.sig_anchor_min) if h0 > 0 else None
                extra, q_ep, accepted = None, None, False
                if args.hold_good_anchor:
                    # judge the newest epoch ONCE, from the window ending at it, and freeze the verdict
                    # (later windows reaching back into it must not turn a good anchor bad)
                    qj = W.anchor_sig if W.has_gnss else np.nan
                    good_j = bool(np.isfinite(qj) and qj <= args.good_anchor_sig)   # enough clean satellites
                    if good_j and args.gate_good and last_good >= 0:
                        # ... and it must agree with the dead-reckoned last good position
                        pred = good_pos + dr[j_] - dr[last_good]
                        sdr = args.sig_anchor_min + args.dr_drift * (path[j_] - path[last_good])
                        dist = float(np.hypot(*(Xs[-1, :2] - pred[:2])))
                        gate = max(args.good_gate_min, 3 * sdr)
                        if dist > gate:
                            rej_since = t[j_] if rej_since is None else rej_since
                            if t[j_] - rej_since > args.good_accept_after:   # GNSS keeps disagreeing: DR was wrong
                                accepted, rej_since = True, None
                            else:
                                good_j = False
                        else:
                            rej_since = None
                        dbg.append((j_, last_good, dist, gate, not good_j, accepted, float(qj)))
                    q_store[j_] = qj if (good_j or not np.isfinite(qj)) else max(qj, 5.0)
                    good_store[j_] = good_j
                    q_ep = q_store[h0:b]
                    if 0 <= last_good < h0 and not accepted:
                        # the last good anchor fell out of the history: carry it forward by dead reckoning,
                        # its uncertainty growing with the distance travelled since
                        extra = (0, good_pos + dr[h0] - dr[last_good],
                                 args.sig_anchor_min + args.dr_drift * (path[h0] - path[last_good]))
                p_, sa_ = stitch(solC[h0:b], solC_anchor[h0:b], args, causal=True, prior=prior, sig_q=solC_q[h0:b],
                                 extra=extra, good_sig=args.good_anchor_sig if args.hold_good_anchor else None,
                                 q_epoch=q_ep)
                out[b - 1, :3], sig_anchor[b - 1] = p_[-1], sa_[-1]
                if args.hold_good_anchor:
                    dbg2.append((j_, h0, last_good, None if extra is None else float(extra[2]),
                                 Xs[-1, :2].copy(), p_[-1, :2].copy(), int(np.sum(np.isfinite(q_ep) & (q_ep > args.good_anchor_sig)))))
                    if good_store[j_]:
                        last_good = j_
                    if last_good >= h0:                     # keep the latest estimate of the last good epoch
                        good_pos = p_[last_good - h0].copy()
            last = W.mloc == W.M - 1
            w_pr_sum[W.meas[last]], w_dop_sum[W.meas[last]], w_pr_cnt[W.meas[last]] = w_pr[last], w_dop[last], 1
            if W.M > 1:
                w_vo_sum[b - 2], w_vo_cnt[b - 2] = w_vo[-1], 1
            if wi % 2000 == 0:
                print(f"  window {wi}/{n}  ({time.time() - t_start:.0f} s)")
            continue

        # smoothing: every epoch is in many windows
        vals = np.column_stack([Xs[:, :4], np.cos(Xs[:, H]), np.sin(Xs[:, H]), np.full(len(Xs), s_ws),
                                Xs[:, V:V + 3], Xs[:, DR]])
        sol[np.arange(N, b), np.arange(N, b) - N] = vals    # slot = position of the epoch in window N
        if W.has_gnss:
            sol_anchor[np.arange(N, b), np.arange(N, b) - N] = Xs[:, :3]
        w_pr_sum[W.meas] += w_pr
        w_pr_cnt[W.meas] += 1
        w_dop_sum[W.meas] += w_dop
        w_vo_sum[N:b - 1] += w_vo
        w_vo_cnt[N:b - 1] += 1
        if wi % 2000 == 0:
            print(f"  window {wi}/{n}  ({time.time() - t_start:.0f} s)")

    if n_restart:
        print(f"{n_restart} window(s) failed to converge and were restarted from SPP / Doppler")
    if stop is not None:                                    # debugging: raw window solutions only
        return SimpleNamespace(windows=windows, est=est, sol=sol, out=out if args.causal else None,
                               dbg=dbg if args.causal else None, dbg2=dbg2 if args.causal else None)
    if args.causal:
        out_v, out_d = out[:, V:V + 3], out[:, DR]
        out = out[:, :5]
    else:
        m_ = np.nanmedian(sol, axis=1)
        out = np.column_stack([m_[:, :4], np.arctan2(m_[:, 5], m_[:, 4])])
        out_s = m_[:, 6]
        out_v, out_d = m_[:, 7:10], m_[:, 10]
        if args.combine == "stitch":
            out[:, :3], sig_anchor = stitch(sol[:, :, :3], sol_anchor, args)
        else:
            sig_anchor = np.full(n, np.nan)
    w_pr_out = w_pr_sum / np.maximum(w_pr_cnt, 1)
    w_dop_out = w_dop_sum / np.maximum(w_pr_cnt, 1)
    w_vo_out = w_vo_sum / np.maximum(w_vo_cnt, 1)

    return SimpleNamespace(**locals())


def write_outputs(P, R, args):
    t, n, F, ep, sf, sit, pvt = P.t, P.n, P.F, P.ep, P.sf, P.sit, P.pvt
    spp_ok, spp_enu, nsat, prn_sel, k_global, t_start = P.spp_ok, P.spp_enu, P.nsat, P.prn_sel, P.k_global, P.t_start
    out, out_s, w_pr_out, w_vo_out, spread = R.out, R.out_s, R.w_pr_out, R.w_vo_out, R.sig_anchor
    w_dop_out, out_v = R.w_dop_out, R.out_v
    mode = " + ".join(["Pseudorange"] + (["Doppler"] if args.use_doppler else []) + (["OpenVO"] if args.use_vo else []))
    mode += " · causal" if args.causal else " · smoothing"
    v_kmh = np.hypot(out_v[:, 0], out_v[:, 1]) * 3.6
    # ---------------------------------------------------------------- outputs
    lat_f, lon_f, _ = F.to_latlon(out[:, :3])
    lat_s, lon_s = np.full(n, np.nan), np.full(n, np.nan)
    lat_s[spp_ok], lon_s[spp_ok], _ = F.to_latlon(spp_enu[spp_ok])

    step = np.concatenate([[0.0], np.hypot(*np.diff(out[:, :2], axis=0).T)])
    dist = np.cumsum(step)
    speed = np.concatenate([[0.0], step[1:] / np.diff(t)]) * 3.6
    down = w_pr_out < 0.3
    n_down = np.bincount(ep[down], minlength=n)
    down_prn = [""] * n
    for e_, p_ in zip(ep[down], prn_sel[down]):
        down_prn[e_] += ("," if down_prn[e_] else "") + sat_name(p_)

    pvt_t = pvt["itow"] / 1000.0
    utc_p = (pvt["hour"] * 3600 + pvt["minute"] * 60 + pvt["second"] + pvt["nano"] * 1e-9) % 86400
    utc = np.interp(t, pvt_t, utc_p)                        # receiver time -> UTC (leap seconds)
    player = np.interp((t - args.lag) * 1000, sit, sf) / P.player_fps

    pvt_in = (pvt_t >= t[0]) & (pvt_t <= t[-1])
    sep = np.hypot(*(spp_enu[:, :2] - out[:, :2]).T)

    def jitter(P):
        """RMS of the horizontal second difference over consecutive 0.2 s epochs, m."""
        ok = np.isfinite(P[:, 0])
        dd = P[2:, :2] - 2 * P[1:-1, :2] + P[:-2, :2]
        reg = (np.abs(np.diff(t)) < 0.25)
        m_ = ok[2:] & ok[1:-1] & ok[:-2] & reg[1:] & reg[:-1]
        return float(np.sqrt(np.mean(np.sum(dd[m_] ** 2, 1))))

    summary = dict(
        mode=mode, outages=[[round(a, 2), round(b, 2)] for a, b in P.outages], ubx=args.ubx, poses=args.poses, window_s=args.window, epochs=int(n),
        duration_s=float(t[-1] - t[0]), k_global=k_global,
        distance_km=dict(spp_vo=float(dist[-1] / 1000),
                         spp=float(np.nansum(np.hypot(*np.diff(spp_enu[spp_ok, :2], axis=0).T)) / 1000)),
        spp_solved_pct=float(spp_ok.mean() * 100),
        pr_downweighted_pct=float(down.mean() * 100),
        dop_downweighted_pct=float((w_dop_out < 0.3).mean() * 100) if args.use_doppler else None,
        vo_downweighted_pct=float((w_vo_out < 0.3).mean() * 100),
        spp_vs_sppvo_m=dict(zip(["median", "p90", "p99", "max"],
                                np.nanpercentile(sep, [50, 90, 99, 100]).round(2).tolist())),
        window_spread_m=None if args.causal else
        dict(zip(["median", "p90", "p99"], np.nanpercentile(spread, [50, 90, 99]).round(2).tolist())),
        vo_led_pct=None if args.causal else float(np.mean(spread > 3.0) * 100),
        jitter_rms_m=dict(spp=jitter(spp_enu), spp_vo=jitter(out)),
        params={k: v for k, v in vars(args).items() if k.startswith(("sig", "cauchy", "vo_", "window", "elev", "cno", "systems", "iters", "lag", "combine", "use_", "causal",
                                                                    "no_long", "nlos", "sat_select", "td_", "scale_hold", "yaw_bias_hold", "heading_hold", "sat_relative", "atten_", "yaw_gain", "baseline_mask", "sat_exclude", "ss_", "sat_ransac", "ransac_", "young", "anchor_q", "hold", "good_", "dr_", "gate", "limit"))},
        runtime_s=round(time.time() - t_start, 1),
    )
    if args.sat_select:                                     # sigma of every pseudorange: model vs after screening
        with open(os.path.join(args.out, "pr_screen.csv"), "w") as f:
            f.write("t_gps,prn,sig_model,sig_used\n")
            for i in range(len(ep)):
                f.write(f"{t[ep[i]]:.3f},{P.D['prn'][i]},{P.D['sig_model'][i]:.3f},{P.D['sig'][i]:.3f}\n")
    with open(os.path.join(args.out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    n_used = np.bincount(ep[P.D["pr_on"]], minlength=n)  # pseudoranges actually used (after cuts / no-pr)
    hdr = ("t_gps,utc_s,video_s,lat,lon,E,N,U,heading_deg,vo_scale,dist_m,speed_kmh,n_sat,n_down,"
           "down_prn,spp_lat,spp_lon,spp_sep_m,window_spread_m,v_kmh,gnss_off,pr_off,sat_limit,limit_prn,limit_elaz,excl_prn,n_pr_used,cno_med")
    with open(os.path.join(args.out, "track.csv"), "w") as f:
        f.write(hdr + "\n")
        for i in range(n):
            f.write(f"{t[i]:.3f},{utc[i]:.2f},{player[i]:.2f},{lat_f[i]:.8f},{lon_f[i]:.8f},"
                    f"{out[i, 0]:.3f},{out[i, 1]:.3f},{out[i, 2]:.3f},{np.degrees(out[i, 4]) % 360:.2f},"
                    f"{np.exp(out_s[i]):.4f},{dist[i]:.2f},{speed[i]:.1f},{P.nsat_avail[i]},{n_down[i]},"
                    f"\"{down_prn[i]}\",{lat_s[i]:.8f},{lon_s[i]:.8f},{sep[i]:.2f},{spread[i]:.2f},{v_kmh[i]:.1f},{int(P.off[i])},{int(P.no_pr[i])},"
                    f"{args.limit_sats if P.lim[i] else 0},\"{' '.join(P.lim_prn.get(int(P.keep[i]), []))}\","
                    f"\"{' '.join(P.lim_geo.get(int(P.keep[i]), []))}\",\"{R.excl_out[i] if args.causal else ''}\",{n_used[i]},{P.cno_med[i]:.1f}\n")

    p_lat, p_lon = pvt["lat"][pvt_in], pvt["lon"][pvt_in]
    data = dict(
        title=os.path.basename(args.ubx), mode=mode, window=args.window, k=round(k_global, 3),
        fused=dict(lat=np.round(lat_f, 8).tolist(), lon=np.round(lon_f, 8).tolist()),
        spp=dict(lat=[None if np.isnan(v) else round(v, 8) for v in lat_s],
                 lon=[None if np.isnan(v) else round(v, 8) for v in lon_s]),
        pvt=dict(lat=np.round(p_lat, 8).tolist(), lon=np.round(p_lon, 8).tolist()),
        utc=np.round(utc, 1).tolist(), video=np.round(player, 1).tolist(),
        dist=np.round(dist, 1).tolist(), speed=np.round(v_kmh, 1).tolist(),
        nsat=nsat.tolist(), ndown=n_down.tolist(), down=down_prn, sep=np.round(sep, 1).tolist(),
        spread=np.round(np.nan_to_num(spread), 1).tolist(), off=P.off.astype(int).tolist(), nopr=P.no_pr.astype(int).tolist(),
        summary=summary,
    )
    html = HTML.replace("__TITLE__", mode).replace("__DATA__", json.dumps(data, separators=(",", ":")))
    with open(os.path.join(args.out, "map.html"), "w") as f:
        f.write(html)
    print(json.dumps({k: summary[k] for k in ["mode", "distance_km", "pr_downweighted_pct", "dop_downweighted_pct",
                                              "vo_downweighted_pct", "spp_vs_sppvo_m",
                                              "window_spread_m", "vo_led_pct", "jitter_rms_m", "runtime_s"]}, indent=1))
    print(f"-> {args.out}/map.html, track.csv, summary.json")


def main():
    args = build_parser().parse_args()
    os.makedirs(args.out, exist_ok=True)
    P = prepare(args)
    R = run_windows(P, args)
    write_outputs(P, R, args)


HTML = r"""<!doctype html>
<html lang="vi">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/leaflet/1.9.4/leaflet.min.css">
<script src="https://cdnjs.cloudflare.com/ajax/libs/leaflet/1.9.4/leaflet.min.js"></script>
<style>
  html, body { margin:0; height:100%; font:13px/1.4 system-ui, sans-serif; color:#1d2433; background:#fff; }
  #map { position:absolute; inset:0; }
  #info { position:absolute; top:10px; right:10px; z-index:1000; background:#fff; border:1px solid #d0d5dd; max-width:300px;
          border-radius:8px; padding:10px 12px; box-shadow:0 4px 16px rgba(0,0,0,.15); font-variant-numeric:tabular-nums; }
  #info b { font-size:14px; }
  .sw { display:inline-block; width:10px; height:10px; border-radius:50%; margin-right:5px; vertical-align:-1px; }
  hr { border:0; border-top:1px solid #eaecf0; }
  @media (max-width: 600px) { #info { left:10px; right:10px; top:auto; bottom:10px; max-width:none; } }
</style>
</head>
<body>
<div id="map"></div>
<div id="info"></div>
<script>
const D = __DATA__;
const N = D.utc.length;
const fmt = s => { const h = Math.floor(s / 3600), m = Math.floor(s / 60) % 60, x = (s % 60).toFixed(1).padStart(4, '0');
                   return `${String(h).padStart(2, '0')}:${String(m).padStart(2, '0')}:${x}`; };
const C = { pvt: '#98a2b3', spp: '#2563eb', fused: '#ea580c', vo: '#a21caf', bad: '#dc2626', off: '#facc15', nopr: '#14b8a6' };
const FL = D.fused.lat.map((v, i) => [v, D.fused.lon[i]]);

const map = L.map('map', { preferCanvas: true });
const bases = {
  'Vệ tinh (Esri)': L.tileLayer('https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}', { maxZoom: 21, maxNativeZoom: 19, attribution: 'Tiles &copy; Esri' }),
  'Bản đồ (OSM)': L.tileLayer('https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png', { maxZoom: 21, maxNativeZoom: 19, attribution: '&copy; OpenStreetMap' }),
};
bases['Vệ tinh (Esri)'].addTo(map);

const pts = (lat, lon, color, r) => {
  const g = L.featureGroup();
  lat.forEach((v, i) => { if (v !== null) L.circleMarker([v, lon[i]], { radius: r, stroke: false, fillColor: color, fillOpacity: .85, interactive: false }).addTo(g); });
  return g;
};
const pvt = pts(D.pvt.lat, D.pvt.lon, C.pvt, 2);
const spp = pts(D.spp.lat, D.spp.lon, C.spp, 2.2).addTo(map);
const fusedLine = L.polyline(FL, { color: C.fused, weight: 2, opacity: .9, interactive: false });
const fusedPts = L.featureGroup();
FL.forEach((p, i) => L.circleMarker(p, { radius: 2.2, stroke: false, fillOpacity: .9, interactive: false,
  fillColor: D.off[i] ? C.off : D.nopr[i] ? C.nopr : D.spread[i] > 3 ? C.vo : C.fused }).addTo(fusedPts));
const fused = L.featureGroup([fusedLine, fusedPts]).addTo(map);
const bad = L.featureGroup();
D.sep.forEach((s, i) => { if (s > 5 && D.spp.lat[i] !== null)
  L.polyline([[D.spp.lat[i], D.spp.lon[i]], FL[i]], { color: C.bad, weight: 1.5, opacity: .8, interactive: false }).addTo(bad); });
bad.addTo(map);

L.control.layers(bases, {
  [`<span class="sw" style="background:${C.fused}"></span>${D.mode} (cửa sổ ${D.window} s)<br>` +
   (D.off.some(v => v) ? `<span class="sw" style="background:${C.off}"></span>&nbsp;&nbsp;chấm vàng: mất GNSS giả lập<br>` : '') +
   (D.nopr.some(v => v) ? `<span class="sw" style="background:${C.nopr}"></span>&nbsp;&nbsp;chấm xanh ngọc: chỉ OpenVO + Doppler (bỏ pseudorange)<br>` : '') +
   `<span class="sw" style="background:${C.vo}"></span>&nbsp;&nbsp;chấm tím: GNSS xấu (các cửa sổ lệch nhau > 3 m), quỹ đạo theo chuyển động tương đối`]: fused,
  [`<span class="sw" style="background:${C.spp}"></span>SPP từng epoch (cùng pseudorange)`]: spp,
  [`<span class="sw" style="background:${C.bad}"></span>Nối SPP ↔ kết quả khi lệch > 5 m`]: bad,
  [`<span class="sw" style="background:${C.pvt}"></span>NAV-PVT của receiver (chỉ tham khảo)`]: pvt,
}, { position: 'topleft', collapsed: false }).addTo(map);
L.control.scale({ imperial: false }).addTo(map);
map.fitBounds(fusedLine.getBounds(), { padding: [20, 20] });

const S = D.summary;
const summary = `<b>${D.title}</b> · ${D.mode} · cửa sổ ${D.window} s<br>${fmt(D.utc[0])} → ${fmt(D.utc[N - 1])} UTC · ${N} epoch<br>` +
  `Quãng đường ${S.distance_km.spp_vo.toFixed(2)} km · thang OpenVO k=${D.k}<br>` +
  `Pseudorange bị giảm trọng số ${S.pr_downweighted_pct.toFixed(1)}% · ` + (S.vo_led_pct === null ? "" : `GNSS xấu ${S.vo_led_pct.toFixed(1)}% thời gian`);
const info = document.getElementById('info');
info.innerHTML = summary;

const cursor = L.circleMarker([0, 0], { radius: 7, color: '#fff', weight: 2, fillColor: '#f59e0b', fillOpacity: 1, interactive: false });
const vt = s => isNaN(s) || s === null ? '–' : fmt(s);
map.on('mousemove', e => {
  const p = map.latLngToContainerPoint(e.latlng);
  let best = -1, bd = 400;
  for (let i = 0; i < N; i++) {
    const q = map.latLngToContainerPoint(FL[i]);
    const d = (q.x - p.x) ** 2 + (q.y - p.y) ** 2;
    if (d < bd) { bd = d; best = i; }
  }
  if (best < 0) { cursor.remove(); info.innerHTML = summary; return; }
  cursor.setLatLng(FL[best]).addTo(map);
  info.innerHTML = summary + `<hr><b>${fmt(D.utc[best])} UTC</b> · video ${vt(D.video[best])}<br>` +
    `${FL[best][0].toFixed(7)}, ${FL[best][1].toFixed(7)}<br>` +
    `Đã đi ${(D.dist[best] / 1000).toFixed(3)} km · ${D.speed[best]} km/h<br>` +
    `${D.nsat[best]} vệ tinh, giảm trọng số ${D.ndown[best]}${D.down[best] ? ' (' + D.down[best] + ')' : ''}<br>` +
    `SPP lệch ${D.sep[best] === null || isNaN(D.sep[best]) ? '–' : D.sep[best] + ' m'} · các cửa sổ lệch nhau ${D.spread[best]} m`;
});
</script>
</body>
</html>
"""

if __name__ == "__main__":
    main()
