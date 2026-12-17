"""
Turn the PPK runs of scripts/run_ppk.sh into a validated reference .pos and compare it with the receiver's NAV-PVT.

Validated reference (same RTKLIB-style columns, so compare_rtk.py / eval_protocol.py / stress_events.py read it):
  Q=1  forward and backward both fixed and within --fix-tol (5 cm) horizontally: a checked fix
  Q=2  otherwise, combined solution; sdn = sde = |forward - backward| / sqrt(2), i.e. the horizontal "sigma" is the
       measured forward/backward disagreement, not RTKLIB's own (optimistic) estimate. The usual rule
       "fix, or float with sigma < 0.5 m" then reads "checked fix, or forward and backward agree within 0.5 m".
  Q=5  forward or backward missing

    python scripts/ppk_validate.py --work <ppk_work dir> --navpvt <navpvt .pos> --out <validated .pos>
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_rtk import en_diff, read_pos  # noqa: E402


def read_full(path):
    rows = [ln for ln in open(path) if ln.strip() and not ln.startswith("%")]
    return rows, read_pos(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--navpvt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--fix-tol", type=float, default=0.05)
    a = ap.parse_args()
    rows, c = read_full(os.path.join(a.work, "ppk_combined.pos"))
    f = read_pos(os.path.join(a.work, "ppk_forward.pos"))
    b = read_pos(os.path.join(a.work, "ppk_backward.pos"))
    key = lambda t: np.round(t * 10).astype(np.int64)  # noqa: E731
    fi = {k: i for i, k in enumerate(key(f["t"]))}
    bi = {k: i for i, k in enumerate(key(b["t"]))}
    n = len(c["t"])
    q = np.full(n, 5)
    sh = np.full(n, np.nan)
    for i, k in enumerate(key(c["t"])):
        if k not in fi or k not in bi:
            continue
        j, m = fi[k], bi[k]
        dE, dN = en_diff(f["lat"][j], f["lon"][j], b["lat"][m], b["lon"][m])
        d = float(np.hypot(dE, dN))
        sh[i] = d
        q[i] = 1 if (f["q"][j] == 1 and b["q"][m] == 1 and d < a.fix_tol) else 2
    with open(a.out, "w") as fo:
        fo.write("% PPK reference validated by forward/backward agreement (scripts/ppk_validate.py)\n"
                 f"% Q=1: forward and backward fixed and within {a.fix_tol} m; Q=2: sdn=sde=|fwd-bwd|/sqrt2; Q=5: no check\n"
                 "%  GPST                  latitude(deg) longitude(deg)  height(m)   Q  ns   sdn(m)   sde(m)   sdu(m)\n")
        for i, ln in enumerate(rows):
            p = ln.split()
            s = sh[i] / np.sqrt(2) if np.isfinite(sh[i]) else 99.0
            fo.write(f"{p[0]} {p[1]} {p[2]:>14} {p[3]:>14} {p[4]:>10} {q[i]:3d} {p[6]:>3} {s:8.4f} {s:8.4f} {p[9]:>8}\n")
    good = (q == 1) | ((q == 2) & (sh < 0.5))
    print(f"PPK epochs {n}: checked fix {np.mean(q == 1) * 100:.1f}%, fwd/bwd < 0.5 m {np.mean((q == 2) & (sh < 0.5)) * 100:.1f}%"
          f"  -> good {good.mean() * 100:.1f}%   (fwd/bwd disagreement of the rest: median {np.nanmedian(sh[q == 2]):.2f} m)")
    print(f"-> {a.out}")

    nav = read_pos(a.navpvt)
    ni = {k: i for i, k in enumerate(key(nav["t"]))}
    navgood = (nav["q"] == 1) | ((nav["q"] == 2) & (nav["sh"] < 0.5))
    pairs = [(i, ni[k]) for i, k in enumerate(key(c["t"])) if k in ni and q[i] == 1 and navgood[ni[k]]]
    print(f"NAV-PVT good epochs: {navgood.mean() * 100:.1f}%;  NAV-PVT minus checked PPK fix ({len(pairs)} epochs), per 5 min:")
    if pairs:
        I, J = map(np.array, zip(*pairs))
        dE, dN = en_diff(nav["lat"][J], nav["lon"][J], c["lat"][I], c["lon"][I])
        t = c["t"][I]
        for s in np.arange(c["t"][0], c["t"][-1], 300):
            m = (t >= s) & (t < s + 300)
            if m.sum() >= 20:
                print(f"  {(s - c['t'][0]) / 60:5.0f} min  n={m.sum():5d}  dE {np.median(dE[m]):+.2f}  dN {np.median(dN[m]):+.2f}"
                      f"  |d| {np.median(np.hypot(dE[m], dN[m])):.2f} m")


if __name__ == "__main__":
    main()
