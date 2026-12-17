"""
Protocol v3: GNSS outages placed ON TURNS (and matched straight controls), scored against the reference.

place   For every turn of results_test/STRESS_V3/<drive>/turns.json (scripts/turn_events.py, noise-flagged turns
        dropped) and every L in 10, 30, 60 s: outage [t0 - 5, t0 - 5 + L] (t0 = start of the turn).
        Straight control for each turn event: the start s closest in time to it such that over [s - 10, s + L + 5]
        no turn >= 30 deg (the turn threshold) is detected, the summed |heading change| over [s, s + L] is < 30 deg,
        the median Doppler speed is >= 3 m/s, and it overlaps no other event of the same L (best effort: a turn
        event without a control is still kept).
        An event is kept only if it is SCORABLE: a good reference epoch exists in its last 30 %.
        Events of one kind and length are split into runs (groups) so that inside a run consecutive events are
        >= 60 s apart (end to next start): the solver recovers between them.
        Only receiver data (NAV-PVT heading / speed) and the reference's AVAILABILITY are used, never an error.
score   per event: horizontal error at the last good-reference epoch of the event (end) and the maximum inside it;
        aggregated per drive / kind / L / configuration, plus pooled over drives.

    python scripts/turn_stress.py place --drive D --ubx U --ref R --out results_test/STRESS_V3/D/events.json
    python scripts/turn_stress.py score --root results_test/STRESS_V3 [--drives ...]
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_rtk import en_diff, read_pos  # noqa: E402
from stress_events import rtk_on  # noqa: E402
from turn_events import find_turns  # noqa: E402
from ubx_pvt import read_nav_pvt  # noqa: E402

LENGTHS = (10, 30, 60)
PRE = 5.0           # outage starts this long before the turn
GAP = 60.0          # end of one event to start of the next inside one run
REF = {"23102026": ("data/MyData/231026/gps1_COM14_navpvt_rtk.pos", 0.5),
       "16102026": ("data/MyData/161026/gps1_COM24_navpvt_rtk.pos", 0.5),
       "10092026_g1": ("data/MyData/10092026/gps1_COM24_ppk_checked.pos", 2.0),
       "03092026_g2": ("data/MyData/030926/gps2_COM24_ppk_checked.pos", 2.0)}


def scorable(rt, good, s0, s1):
    m = (rt >= s0 + 0.7 * (s1 - s0)) & (rt <= s1) & good
    return bool(m.any())


def groups(evs):
    """greedy interval colouring: list of runs, each a list of events >= GAP apart"""
    runs = []
    for e in sorted(evs, key=lambda e: e["s0"]):
        for r in runs:
            if e["s0"] - r[-1]["s1"] >= GAP:
                r.append(e)
                break
        else:
            runs.append([e])
    return runs


def place(a):
    ref_path, sig = REF[a.drive]
    ref = read_pos(ref_path)
    turns = [t for t in json.load(open(a.turns))["turns"] if not t["noise"]]
    pvt = read_nav_pvt(a.ubx, spp_only=False)
    pt, ps, ph = pvt["itow"] / 1000.0, pvt["g_speed"], pvt["head_mot"]
    good, _, _ = rtk_on(ref, pt, sig)                       # reference availability on the NAV-PVT epochs
    small = find_turns(pt, ph, ps, min_turn=30.0)          # anything that is not straight
    ok = ps >= 2.0
    hu = np.full(len(pt), np.nan)
    hu[ok] = np.degrees(np.unwrap(np.radians(ph[ok])))
    t_lo, t_hi = pt[0] + 60.0, pt[-1] - 70.0
    out = {"pre_s": PRE, "gap_s": GAP, "ref": ref_path, "ref_max_sigma": sig, "turn": {}, "straight": {}, "runs": {}}
    for L in LENGTHS:
        te, se = [], []
        tev = [dict(no=i, s0=round(tr["t0"] - PRE, 3), s1=round(tr["t0"] - PRE + L, 3), turn=tr)
               for i, tr in enumerate(json.load(open(a.turns))["turns"], 1) if not tr["noise"]]
        tev = [e for e in tev if t_lo <= e["s0"] and e["s1"] <= t_hi]
        used = [(e["s0"] - 10, e["s1"] + 5) for e in tev]
        for e in tev:
            if not scorable(pt, good, e["s0"], e["s1"]):
                continue
            best = None
            for d in np.arange(0.0, 900.0, 1.0):
                for s in (e["s0"] - d, e["s0"] + d):
                    if s < t_lo or s + L > t_hi:
                        continue
                    lo, hi = s - 10.0, s + L + 5.0
                    if any(not (hi < u0 or lo > u1) for u0, u1 in used):
                        continue
                    if any(not (hi < tr["t0"] or lo > tr["t1"]) for tr in small):
                        continue
                    w = (pt >= s) & (pt <= s + L)
                    if w.sum() < 3 or np.median(ps[w]) < 3.0:
                        continue
                    hw = hu[w][np.isfinite(hu[w])]
                    if len(hw) < 3 or np.abs(np.diff(hw)).sum() > 30.0:
                        continue
                    if not scorable(pt, good, s, s + L):
                        continue
                    best = s
                    break
                if best is not None:
                    break
            te.append(dict(no=e["no"], s0=e["s0"], s1=e["s1"], angle=e["turn"]["angle"],
                           video0=e["turn"]["video0"], speed_kmh=e["turn"]["speed_kmh"]))
            if best is not None:
                used.append((best - 10.0, best + L + 5.0))
                se.append(dict(no=e["no"], s0=round(float(best), 3), s1=round(float(best + L), 3)))
        out["turn"][str(L)], out["straight"][str(L)] = te, se
        for kind, ev in (("turn", te), ("straight", se)):
            for g, r in enumerate(groups(ev)):
                out["runs"][f"{kind[0].upper()}{L}_g{g}"] = ",".join(f"{e['s0']}-{e['s1']}" for e in r)
        n_all = len(tev)
        nr = sum(k[1:].split('_')[0] == str(L) for k in out['runs'])
        print(f"L = {L:2d} s: {len(te)} of {n_all} turn events scorable, {len(se)} straight controls; runs: {nr}")
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(out, open(a.out, "w"), indent=1, ensure_ascii=False)
    print(f"-> {a.out}")


def load(d):
    rows = list(csv.DictReader(open(os.path.join(d, "track.csv"))))
    f = lambda k: np.array([float(r[k]) for r in rows])  # noqa: E731
    return f("t_gps"), f("lat"), f("lon")


def score(a):
    res, pooled = {}, {}
    for drive in a.drives:
        droot = os.path.join(a.root, drive)
        evj = json.load(open(os.path.join(droot, "events.json")))
        ref = read_pos(evj["ref"])
        for kind in ("turn", "straight"):
            for L in LENGTHS:
                evs = evj[kind][str(L)]
                runs = [r for r in evj["runs"] if r.startswith(f"{kind[0].upper()}{L}_")]
                rdir = lambda r: os.path.join(droot, f"{a.variant}_{r}" if a.variant else r)  # noqa: E731
                cfgs = sorted({c for r in runs if os.path.isdir(rdir(r))
                               for c in os.listdir(rdir(r)) if c != "cache"})
                for cfg in cfgs:
                    per = []
                    for r in runs:
                        d = os.path.join(rdir(r), cfg)
                        if not os.path.exists(os.path.join(d, "track.csv")):
                            continue
                        t, la, lo = load(d)
                        good, rl, ro = rtk_on(ref, t, evj["ref_max_sigma"])
                        e_ = np.hypot(*en_diff(la, lo, rl, ro))
                        for s in evj["runs"][r].split(","):
                            s0, s1 = map(float, s.split("-"))
                            m = (t >= s0) & (t <= s1) & good
                            idx = np.where(m)[0]
                            if len(idx) == 0 or t[idx[-1]] < s0 + 0.7 * (s1 - s0):
                                continue
                            ev = next(e for e in evs if abs(e["s0"] - s0) < 1e-3)
                            per.append(dict(no=ev["no"], s0=s0, end_err=round(float(e_[idx[-1]]), 2),
                                            max_err=round(float(np.nanmax(e_[idx])), 2)))
                    if not per:
                        continue
                    per.sort(key=lambda p: p["no"])
                    end = np.array([p["end_err"] for p in per])
                    res.setdefault(drive, {}).setdefault(kind, {}).setdefault(str(L), {})[cfg] = dict(
                        events=len(per), end_med=round(float(np.median(end)), 2), end_mean=round(float(end.mean()), 2),
                        per_event=per)
                    pooled.setdefault(kind, {}).setdefault(str(L), {}).setdefault(cfg, []).extend(
                        [dict(drive=drive, **p) for p in per])
    summ = {}
    print(f"{'kind':<9}{'L':>3} {'config':<14}{'n':>4}{'end med':>9}{'p90':>8}{'max':>8}{'max-in med':>11}")
    for kind in pooled:
        for L in sorted(pooled[kind], key=int):
            for cfg, per in sorted(pooled[kind][L].items()):
                end = np.array([p["end_err"] for p in per])
                mx = np.array([p["max_err"] for p in per])
                summ.setdefault(kind, {}).setdefault(L, {})[cfg] = dict(
                    n=len(per), end_med=round(float(np.median(end)), 2), end_p90=round(float(np.percentile(end, 90)), 1),
                    end_max=round(float(end.max()), 1), max_med=round(float(np.median(mx)), 2))
                s_ = summ[kind][L][cfg]
                print(f"{kind:<9}{L:>3} {cfg:<14}{s_['n']:>4}{s_['end_med']:>9}{s_['end_p90']:>8}{s_['end_max']:>8}"
                      f"{s_['max_med']:>11}")
            print()
    json.dump(dict(pooled_summary=summ, per_drive=res, pooled_events=pooled),
              open(os.path.join(a.root, f"stress_v3_eval{'_' + a.variant if a.variant else ''}.json"), "w"), indent=1)
    print(f"-> {os.path.join(a.root, 'stress_v3_eval' + ('_' + a.variant if a.variant else '') + '.json')}")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("place")
    p.add_argument("--drive", required=True)
    p.add_argument("--ubx", required=True)
    p.add_argument("--turns", required=True)
    p.add_argument("--out", required=True)
    s = sub.add_parser("score")
    s.add_argument("--root", default="results_test/STRESS_V3")
    s.add_argument("--drives", nargs="*", default=list(REF))
    s.add_argument("--variant", default="", help="score <variant>_<run> directories, e.g. K1 for satellite-limited runs")
    a = ap.parse_args()
    place(a) if a.cmd == "place" else score(a)


if __name__ == "__main__":
    main()
