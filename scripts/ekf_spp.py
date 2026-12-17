"""
Conventional baseline: loosely coupled EKF on ordinary per-epoch SPP (none of the proposed screening or OpenVO fixes).

    --mode spp      state [E N U vE vN vU], constant-velocity model; updates: per-epoch SPP position and Doppler
                    velocity (the receiver-style PVT), chi-square gated. No SPP (< 5 satellites, outage): predict only.
    --mode spp_vo   + OpenVO, standard loose coupling: state adds camera heading h and OpenVO log-scale s;
                    prediction p_EN += e^s R(h) d_vo, h += dyaw (raw OpenVO, no turn gain); pseudo-measurement
                    v_EN = e^s R(h) d_vo / dt ties h and s to the Doppler velocity. No scale / heading holds.

Inputs come from spp_vo_window.prepare (same per-epoch SPP, Doppler velocity, OpenVO steps, outage / limit options),
so pass the usual spp_vo_window options WITHOUT --sat-select / --hard-cut / --scale-hold / --yaw-gain-auto.
Writes the same track.csv as spp_vo_window.py.

    python scripts/ekf_spp.py --mode spp ... --out results_test/EKF_SPP/<drive>/E1_spp
"""
import os
import sys
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spp_vo_window as SW  # noqa: E402

CHI2_3, CHI2_2 = 16.27, 13.82          # 99.9 % gates


def run(P, mode, sig_pos_h=5.0, sig_pos_v=10.0, reset_after=5.0, sig_vel=0.3, q_acc=1.0, sig_vo_abs=0.05, sig_vo_rel=0.05,
        sig_yaw=np.radians(0.5), q_s=1e-4, sig_vo_vel=0.5):
    t, n = P.t, P.n
    spp = P.spp_enu
    vel = P.vel[P.keep] @ P.F.R.T
    vok = P.vok
    vo = mode == "spp_vo"
    nx = 8 if vo else 6
    out = np.full((n, 5), np.nan)
    out_v = np.full((n, 3), np.nan)
    out_s = np.zeros(n)
    x = P_ = None
    n_rej = n_reset = 0
    rej_since = None
    for k in range(n):
        if x is None:                                         # start at the first epoch with SPP + velocity
            if not (np.isfinite(spp[k, 0]) and vok[k]):
                continue
            h0 = np.arctan2(vel[k, 0], vel[k, 1])
            x = np.r_[spp[k], vel[k], [h0, 0.0]][:nx]
            P_ = np.diag(np.r_[[25, 25, 100], [1, 1, 1], [np.radians(30) ** 2, 1.0]][:nx])
        else:
            dt = t[k] - t[k - 1]
            Fm = np.eye(nx)
            Q = np.zeros((nx, nx))
            if vo:
                h, s = x[6], x[7]
                r_, f_ = P.d_vo[k - 1]
                es = np.exp(s)
                dEN = es * np.array([f_ * np.sin(h) + r_ * np.cos(h), f_ * np.cos(h) - r_ * np.sin(h)])
                ddh = es * np.array([f_ * np.cos(h) - r_ * np.sin(h), -f_ * np.sin(h) - r_ * np.cos(h)])
                x[0:2] += dEN
                x[2] += x[5] * dt
                x[6] += P.dyaw[k - 1]
                Fm[0:2, 6], Fm[0:2, 7] = ddh, dEN
                Fm[2, 5] = dt
                sv = sig_vo_abs + sig_vo_rel * np.hypot(*dEN)
                Q[0, 0] = Q[1, 1] = sv ** 2
                Q[2, 2] = (0.5 * q_acc * dt ** 2) ** 2
                Q[3:6, 3:6] = np.eye(3) * (q_acc * dt) ** 2
                Q[6, 6] = sig_yaw ** 2
                Q[7, 7] = q_s * dt
            else:
                x[0:3] += x[3:6] * dt
                Fm[0:3, 3:6] = np.eye(3) * dt
                G = np.r_[np.eye(3) * 0.5 * dt ** 2, np.eye(3) * dt]
                Q = G @ G.T * q_acc ** 2
            P_ = Fm @ P_ @ Fm.T + Q

            def update(z, Hm, R, gate):
                nonlocal x, P_, n_rej
                y = z - Hm @ x
                S = Hm @ P_ @ Hm.T + R
                if y @ np.linalg.solve(S, y) > gate:
                    n_rej += 1
                    return False
                K = P_ @ Hm.T @ np.linalg.inv(S)
                x = x + K @ y
                P_ = (np.eye(nx) - K @ Hm) @ P_
                return True

            if np.isfinite(spp[k, 0]):
                Hm = np.zeros((3, nx))
                Hm[:, 0:3] = np.eye(3)
                if update(spp[k], Hm, np.diag([sig_pos_h ** 2, sig_pos_h ** 2, sig_pos_v ** 2]), CHI2_3):
                    rej_since = None
                else:
                    rej_since = t[k] if rej_since is None else rej_since
                    if t[k] - rej_since > reset_after:          # SPP keeps disagreeing: the filter is lost
                        x[0:3] = spp[k]
                        P_[0:3, :] = 0.0
                        P_[:, 0:3] = 0.0
                        P_[0:3, 0:3] = np.diag([sig_pos_h ** 2, sig_pos_h ** 2, sig_pos_v ** 2])
                        rej_since, n_reset = None, n_reset + 1
            if vok[k]:
                Hm = np.zeros((3, nx))
                Hm[:, 3:6] = np.eye(3)
                update(vel[k], Hm, np.eye(3) * sig_vel ** 2, CHI2_3)
            if vo and dt > 0 and np.hypot(*P.d_vo[k - 1]) > 0.05:
                # v_EN - e^s R(h) d / dt = 0: heading and scale of OpenVO from the velocity state
                h, s = x[6], x[7]
                r_, f_ = P.d_vo[k - 1]
                es = np.exp(s) / dt
                pred = es * np.array([f_ * np.sin(h) + r_ * np.cos(h), f_ * np.cos(h) - r_ * np.sin(h)])
                ddh = es * np.array([f_ * np.cos(h) - r_ * np.sin(h), -f_ * np.sin(h) - r_ * np.cos(h)])
                Hm = np.zeros((2, nx))
                Hm[:, 3:5] = np.eye(2)
                Hm[:, 6], Hm[:, 7] = -ddh, -pred
                y = -(x[3:5] - pred)                              # z = 0
                S = Hm @ P_ @ Hm.T + np.eye(2) * sig_vo_vel ** 2
                if y @ np.linalg.solve(S, y) <= CHI2_2:
                    K = P_ @ Hm.T @ np.linalg.inv(S)
                    x = x + K @ y
                    P_ = (np.eye(nx) - K @ Hm) @ P_
        out[k, :3], out_v[k] = x[:3], x[3:6]
        out[k, 3] = 0.0
        out[k, 4] = x[6] if vo else np.arctan2(x[3], x[4])
        if vo:
            out_s[k] = x[7]
    first = np.argmax(np.isfinite(out[:, 0]))
    out[:first], out_v[:first] = out[first], out_v[first]
    print(f"EKF ({mode}): {n_rej} gated updates, {n_reset} position resets")
    ne = len(P.ep)
    return SimpleNamespace(out=out, out_s=out_s, out_v=out_v, w_pr_out=np.ones(ne), w_dop_out=np.ones(ne),
                           w_vo_out=np.ones(max(n - 1, 0)), sig_anchor=np.full(n, np.nan), excl_out=[""] * n)


def main():
    ap = SW.build_parser()
    ap.add_argument("--mode", choices=("spp", "spp_vo"), default="spp")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    P = SW.prepare(args)
    R = run(P, args.mode)
    SW.write_outputs(P, R, args)


if __name__ == "__main__":
    main()
