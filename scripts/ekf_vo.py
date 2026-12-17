"""
Kalman-filter baseline for spp_vo_window.py: an iterated, robust EKF with EXACTLY the same inputs and measurement
models (corrected pseudoranges and their sigmas incl. --sat-select / --hard-cut screening, Doppler, OpenVO step and
turn incl. --yaw-gain-auto, kinematics, clock, height), so the only difference is the estimator:

    sliding window (25 epochs, re-linearised every epoch)   vs   EKF (state + covariance, past fixed)

Every step solves the two-epoch problem {k, k+1} with spp_vo_window.Window (same factors, same Huber -> Cauchy
re-weighting), plus a full-covariance prior on [x_k, s, wb] from the previous posterior, then marginalises x_k
(Schur complement). This is an iterated EKF (fixed-lag smoother with lag 1). OpenVO log-scale s and yaw-rate bias
wb are states with random-walk process noise --scale-hold (per epoch) and --yaw-bias-hold (deg/s per epoch), the
same random walk the sliding window uses between consecutive windows. --heading-hold is not used (the covariance
carries the heading). Accepts every spp_vo_window.py option; writes the same track.csv / summary.json / map.html.

    python scripts/ekf_vo.py --ubx ... --poses ... <same options as spp_vo_window.py> --out results_test/EKF/...
"""
import copy
import os
import sys
import time
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spp_vo_window as SW  # noqa: E402
from spp_vo_window import B, DR, H, NS, V, Window  # noqa: E402

IDX_PREV = np.r_[np.arange(NS), [2 * NS, 2 * NS + 1]]        # x_k, s, wb in the two-epoch vector
IDX_NEW = np.r_[np.arange(NS, 2 * NS), [2 * NS, 2 * NS + 1]]  # x_{k+1}, s, wb


class Step(Window):
    """Two-epoch window with a Gaussian prior (mean m, square-root information L) on x_k, s, wb."""

    def __init__(self, D, k, args, m, L):
        super().__init__(D, k, k + 2, args)
        self.sig_s = self.sig_w = 1e6                         # replaced by the full prior below
        self.m, self.L = m, L

    def residuals(self, x, w_pr, w_dop, w_vo):
        r, J = super().residuals(x, w_pr, w_dop, w_vo)
        d = x[IDX_PREV] - self.m
        d[H] = np.angle(np.exp(1j * d[H]))
        Jp = np.zeros((len(d), self.n))
        Jp[:, IDX_PREV] = self.L
        return np.concatenate([r, self.L @ d]), np.vstack([J, Jp])


def run_ekf(P, args):
    t, n, D, d_vo, dyaw, s0 = P.t, P.n, P.D, P.d_vo, P.dyaw, P.s0
    rx_enu, clk_i, keep, vel_init, drift_init, t_start = P.rx_enu, P.clk_i, P.keep, P.vel_init, P.drift_init, P.t_start
    a = copy.copy(args)
    a.causal = False                       # Window.solve: no causal no-GNSS heading prior (covariance does it)
    a.heading_hold = 0.0                   # no heading prior around the warm start
    q_s = args.scale_hold ** 2 if args.scale_hold > 0 else 1e-4
    q_w = np.radians(args.yaw_bias_hold if args.scale_hold > 0 else 0.1) ** 2

    h0 = np.arctan2(vel_init[0, 0], vel_init[0, 1])
    m = np.array([*rx_enu[0], clk_i[keep[0]], h0, *vel_init[0], drift_init[0], s0, 0.0])
    sd0 = np.array([30, 30, 30, 1e3, np.radians(60), 3, 3, 3, 10, 1.0, np.radians(1.0)])
    L = np.diag(1 / sd0)
    out = np.full((n, NS), np.nan)
    out_s = np.full(n, np.nan)
    w_pr_out, w_dop_out = np.ones(len(P.ep)), np.ones(len(P.ep))
    w_vo_out = np.ones(max(n - 1, 0))
    n_fail = 0
    for k in range(n - 1):
        W = Step(D, k, a, m, L)
        dt = t[k + 1] - t[k]
        hh = m[H]
        if args.use_vo:
            r_, f_ = d_vo[k] * np.exp(m[NS])
            dp = [f_ * np.sin(hh) + r_ * np.cos(hh), f_ * np.cos(hh) - r_ * np.sin(hh), 0.0]
        else:
            dp = m[V:V + 3] * dt
        x_new = [m[0] + dp[0], m[1] + dp[1], m[2] + dp[2], m[B] + m[DR] * dt, hh + dyaw[k] + m[NS + 1] * dt,
                 *m[V:V + 3], m[DR]]
        x = np.concatenate([m[:NS], x_new, m[NS:]])
        x, w_pr, w_dop, w_vo = W.solve(x, iters=args.iters * (3 if k == 0 else 1))
        if not np.isfinite(x).all():
            n_fail += 1
            x = np.concatenate([m[:NS], x_new, m[NS:]])
            w_pr, w_dop, w_vo = np.ones(len(W.rho)), np.ones(len(W.rho)), np.ones(1)
        r, J = W.residuals(x, w_pr, w_dop, w_vo)
        Hm = J.T @ J + 1e-9 * np.eye(W.n)
        cov = np.linalg.inv(Hm)[np.ix_(IDX_NEW, IDX_NEW)]
        cov[NS, NS] += q_s                                     # random walk of OpenVO scale and yaw-rate bias
        cov[NS + 1, NS + 1] += q_w
        m = x[IDX_NEW].copy()
        try:
            L = np.linalg.cholesky(np.linalg.inv(cov)).T
        except np.linalg.LinAlgError:
            L = np.diag(1 / np.sqrt(np.maximum(np.diag(cov), 1e-12)))
        if k == 0:
            out[0], out_s[0] = x[:NS], x[2 * NS]
        out[k + 1], out_s[k + 1] = m[:NS], m[NS]
        last = W.mloc == 1
        w_pr_out[W.meas[last]], w_dop_out[W.meas[last]] = w_pr[last], w_dop[last]
        if k == 0:
            w_pr_out[W.meas[~last]], w_dop_out[W.meas[~last]] = w_pr[~last], w_dop[~last]
        w_vo_out[k] = w_vo[-1] if len(w_vo) else 1.0
        if k % 2000 == 0:
            print(f"  EKF step {k}/{n}  ({time.time() - t_start:.0f} s)")
    if n_fail:
        print(f"{n_fail} EKF step(s) failed and kept the prediction")
    return SimpleNamespace(out=out[:, :5], out_s=out_s, out_v=out[:, V:V + 3], w_pr_out=w_pr_out, w_dop_out=w_dop_out,
                           w_vo_out=w_vo_out, sig_anchor=np.full(n, np.nan), excl_out=[""] * n)


def main():
    args = SW.build_parser().parse_args()
    if not args.causal:
        raise SystemExit("ekf_vo.py is causal by construction: pass --causal (same settings as the window runs)")
    os.makedirs(args.out, exist_ok=True)
    P = SW.prepare(args)
    R = run_ekf(P, args)
    SW.write_outputs(P, R, args)


if __name__ == "__main__":
    main()
