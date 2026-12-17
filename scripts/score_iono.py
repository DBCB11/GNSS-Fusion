"""
Compare runs (e.g. Klobuchar vs --iono dual, sliding window vs EKF) against each drive's reference:
RTK with a fixed base for 23/10 and 16/10, the checked PPK (scripts/ppk_validate.py) for 10/09 and 03/09.
Reference epochs: fix, or float with horizontal sigma < 0.5 m. Per run: raw horizontal error median / p95,
the common offset (median dE, dN) and the median error once that offset is removed.

    python scripts/score_iono.py --runs NAME=DIR[@DRIVE] ...    (DRIVE from the directory name if omitted)
    python scripts/score_iono.py --drives 23102026 16102026 --sets EVAL IONO --configs B2_base P_full
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_rtk import en_diff, read_pos  # noqa: E402

REF = {"23102026": "data/MyData/231026/gps1_COM14_navpvt_rtk.pos",
       "16102026": "data/MyData/161026/gps1_COM24_navpvt_rtk.pos",
       "10092026_g1": "data/MyData/10092026/gps1_COM24_ppk_checked.pos",
       "03092026_g2": "data/MyData/030926/gps2_COM24_ppk_checked.pos"}


def score(track, ref, max_sig=0.5):
    rows = list(csv.DictReader(open(track)))
    t = np.array([float(r["t_gps"]) for r in rows])
    la, lo = np.array([float(r["lat"]) for r in rows]), np.array([float(r["lon"]) for r in rows])
    pos = {k: i for i, k in enumerate(np.round(ref["t"] * 10).astype(np.int64))}
    j = np.array([pos.get(k, -1) for k in np.round(t * 10).astype(np.int64)])
    ok = j >= 0
    jj = j[ok]
    good = (ref["q"][jj] == 1) | ((ref["q"][jj] == 2) & (ref["sh"][jj] < max_sig))
    dE, dN = en_diff(la[ok][good], lo[ok][good], ref["lat"][jj][good], ref["lon"][jj][good])
    m = np.isfinite(dE)
    dE, dN = dE[m], dN[m]
    e = np.hypot(dE, dN)
    oE, oN = np.median(dE), np.median(dN)
    return dict(n=int(len(e)), median=round(float(np.median(e)), 2), p95=round(float(np.percentile(e, 95)), 2),
                off_E=round(float(oE), 2), off_N=round(float(oN), 2),
                median_debiased=round(float(np.median(np.hypot(dE - oE, dN - oN))), 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drives", nargs="*", default=list(REF))
    ap.add_argument("--sets", nargs="*", default=["EVAL", "IONO"])
    ap.add_argument("--configs", nargs="*", default=["B1_gnss_only", "B2_base", "B6_vofix", "P_full", "A6_novo_filter"])
    ap.add_argument("--out", default="results_test/IONO/score_iono.json")
    a = ap.parse_args()
    res = {}
    for d in a.drives:
        ref = read_pos(REF[d])
        print(f"== {d}  (reference {os.path.basename(REF[d])})")
        print(f"   {'config':<16}{'set':<10}{'n':>6}{'median':>8}{'p95':>8}{'offset E':>10}{'offset N':>10}{'debiased med':>14}")
        for c in a.configs:
            for s in a.sets:
                p = f"results_test/{s}/{d}/{c}/track.csv"
                if not os.path.exists(p):
                    continue
                r = score(p, ref)
                res.setdefault(d, {}).setdefault(c, {})[s] = r
                print(f"   {c:<16}{s:<10}{r['n']:>6}{r['median']:>8}{r['p95']:>8}{r['off_E']:>10}{r['off_N']:>10}"
                      f"{r['median_debiased']:>14}")
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(res, open(a.out, "w"), indent=1)
    print(f"-> {a.out}")


if __name__ == "__main__":
    main()
