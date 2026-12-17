"""
Numbers for the main paper (window + OpenVO, no satellite screening), from
  results_test/SPPLEAK_FIX/c3        main method (S3_vofix + --carry-prior 3), window without VO, ablations, EKF-same-models
  results_test/STRESS_V3C      EKF + SPP baselines, and the main method without the carry-over prior
Run turn_stress.py score on CARRY/c3 (plain and --variant K1/K2/K3) first.

    python scripts/paper_tables.py --out results_test/CARRY/paper_tables.json
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.stats import wilcoxon

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_rtk import read_pos  # noqa: E402
from score_iono import REF, score  # noqa: E402

C3, V3C = "results_test/SPPLEAK_FIX/c3", "results_test/STRESS_V3C"
DR = {"23102026": "A", "16102026": "B", "10092026_g1": "C", "03092026_g2": "D"}
# paper name -> (root, config)
M = {"Proposed": (C3, "S3_vofix"), "EKF + SPP": (V3C, "E_spp"), "EKF + SPP + raw OpenVO": (V3C, "E_spp_vo"),
     "EKF + SPP + OpenVO + turn gain": (V3C, "E_spp_vo_gain"), "Window - VO": (C3, "S1_gnss_only"),
     "EKF-same-models": (C3, "M_ekf"),
     "- turn gain": (C3, "M_no_gain"), "- heading hold": (C3, "M_no_headhold"),
     "- scale/bias holds": (C3, "M_no_holds"), "raw OpenVO (no corrections)": (C3, "M_rawvo"),
     "- carry-over prior": (V3C, "S3_vofix")}
BASE = ["EKF + SPP", "EKF + SPP + raw OpenVO", "EKF + SPP + OpenVO + turn gain", "Window - VO", "EKF-same-models"]
ABL = ["- turn gain", "- heading hold", "- scale/bias holds", "raw OpenVO (no corrections)", "- carry-over prior"]


def load(variant):
    J = {r: json.load(open(f"{r}/stress_v3_eval{'_' + variant if variant else ''}.json"))["pooled_events"]
         for r in (C3, V3C)}
    out = {}
    for name, (root, cfg) in M.items():
        if variant and name == "EKF + SPP + raw OpenVO":   # < 4 satellites: no SPP, identical to the outage
            root, src = V3C, json.load(open(f"{V3C}/stress_v3_eval.json"))["pooled_events"]
        elif variant and name == "- carry-over prior":     # K runs without the prior: scripts/run_k_nocarry.sh
            cfg, src = "M_nocarry", J[C3]
        else:
            src = J[root]
        for kind in src:
            for L in src[kind]:
                if variant and L != "30":
                    continue
                if cfg in src[kind][L]:
                    out.setdefault(kind, {}).setdefault(L, {})[name] = {(p["drive"], p["no"]): p["end_err"]
                                                                        for p in src[kind][L][cfg]}
    return out


def paired(a, b, rng):
    k = sorted(set(a) & set(b))
    x, y = np.array([a[i] for i in k]), np.array([b[i] for i in k])
    r = x / np.maximum(y, 1e-3)
    drv = np.array([i[0] for i in k])
    ev = [np.median(r[rng.integers(0, len(r), len(r))]) for _ in range(2000)]
    ud = list(DR)
    ud = [d for d in ud if (drv == d).any()]
    cl = []
    for _ in range(2000):
        pick = rng.choice(ud, len(ud))
        cl.append(np.median(np.concatenate([r[drv == d] for d in pick])))
    st = wilcoxon(x, y) if np.any(x != y) else None
    per = {DR[d]: round(float(np.median(r[drv == d])), 2) for d in ud}
    noA = drv != "23102026"
    stA = wilcoxon(x[noA], y[noA]) if np.any(x[noA] != y[noA]) else None
    return dict(n=len(k), ratio=round(float(np.median(r)), 2), wins=round(float(np.mean(x < y) * 100)),
                ev_ci=[round(float(v), 2) for v in np.percentile(ev, [2.5, 97.5])],
                cl_ci=[round(float(v), 2) for v in np.percentile(cl, [2.5, 97.5])],
                W=float(st.statistic) if st else None, p=float(st.pvalue) if st else 1.0,
                drives_below=int(sum(v < 1 for v in per.values())), n_drives=len(per), per_drive=per,
                ratio_noA=round(float(np.median(r[noA])), 2), p_noA=float(stA.pvalue) if stA else 1.0)


def summary(d):
    v = np.array(list(d.values()))
    per = {}
    for dr in DR:
        w = [e for (k, _), e in d.items() if k == dr]
        if w:
            per[DR[dr]] = dict(n=len(w), med=round(float(np.median(w)), 1))
    w = [e for (k, _), e in d.items() if k != "23102026"]
    per["BCD"] = dict(n=len(w), med=round(float(np.median(w)), 1))
    return dict(n=len(v), med=round(float(np.median(v)), 1), p95=round(float(np.percentile(v, 95)), 1), per_drive=per)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results_test/CARRY/paper_tables.json")
    a = ap.parse_args()
    res = {}
    for variant in ("", "K1", "K2", "K3"):
        E = load(variant)
        key = variant or "outage"
        for kind in E:
            for L in E[kind]:
                P = E[kind][L]
                if "Proposed" not in P:
                    continue
                rng = np.random.default_rng(0)
                blk = res.setdefault(key, {}).setdefault(kind, {}).setdefault(L, {})
                blk["summary"] = {m: summary(P[m]) for m in P}
                blk["paired"] = {m: paired(P["Proposed"], P[m], rng) for m in BASE + ABL if m in P}
                if "Window - VO" in P:   # does OpenVO help the window?  Window - VO vs EKF + SPP
                    blk["paired_windowVO_vs_EKFSPP"] = paired(P["Window - VO"], P["EKF + SPP"], rng)
    normal = {}
    for d in DR:
        ref = read_pos(REF[d])
        for m, (root, cfg) in M.items():
            p = f"{root}/{d}/NORMAL/{cfg}/track.csv"
            if os.path.exists(p):
                normal.setdefault(m, {})[DR[d]] = score(p, ref)
    res["normal"] = normal
    json.dump(res, open(a.out, "w"), indent=1)
    for key in ("outage", "K1", "K2", "K3"):
        for kind in res.get(key, {}):
            for L, blk in res[key][kind].items():
                print(f"== {key} {kind} {L}")
                for m, s in blk["summary"].items():
                    pr = blk["paired"].get(m)
                    t = (f"ratio {pr['ratio']:.2f} ev{pr['ev_ci']} cl{pr['cl_ci']} p={pr['p']:.2g} "
                         f"{pr['drives_below']}/{pr['n_drives']} noA {pr['ratio_noA']} p={pr['p_noA']:.2g}") if pr else ""
                    print(f"  {m:<32} n={s['n']:3d} med {s['med']:7.1f} p95 {s['p95']:7.1f}  {t}")
    for m, v in normal.items():
        print(f"{m:<32}", "  ".join(f"{d} {s['median']:.2f}/{s['p95']:.1f}" for d, s in v.items()))
    print("->", a.out)


if __name__ == "__main__":
    main()
