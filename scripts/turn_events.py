"""
Protocol v3, step 1: find the turns of a drive from the receiver's own Doppler heading (NAV-PVT headMot), no
reference used, and list them with video times so they can be checked by eye.

Turn = a run of epochs with |heading rate| >= --rate deg/s (heading smoothed over --smooth s, only while
gSpeed >= --min-speed), runs closer than --merge s merged, total heading change >= --min-turn deg.
Video time from the drive's track.csv (t_gps -> video_s, the same SYNC as every run).

    python scripts/turn_events.py --drive 23102026 --ubx U --track results_test/EVAL/23102026/B2_base/track.csv \
        --out results_test/STRESS_V3/23102026/turns.json
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ubx_pvt import read_nav_pvt  # noqa: E402


def mmss(s):
    return f"{int(s // 60):02d}:{s % 60:04.1f}"


def find_turns(t, head_deg, speed, rate=3.0, smooth=2.0, min_speed=2.0, merge=3.0, min_turn=30.0):
    ok = speed >= min_speed
    t, h = t[ok], np.unwrap(np.radians(head_deg[ok]))
    if len(t) < 5:
        return []
    dt = np.median(np.diff(t))
    k = max(1, int(round(smooth / dt)))
    hs = np.convolve(h, np.ones(k) / k, mode="same")
    r = np.degrees(np.gradient(hs, t))
    r[np.r_[False, np.diff(t) > 3 * dt]] = 0.0               # no rate across gaps (stops, missing epochs)
    on = np.abs(r) >= rate
    runs, i = [], 0
    while i < len(on):
        if on[i]:
            j = i
            while j + 1 < len(on) and on[j + 1] and np.sign(r[j + 1]) == np.sign(r[i]):
                j += 1
            runs.append([i, j])
            i = j + 1
        else:
            i += 1
    merged = []
    for a, b in runs:                                         # same direction and close: one turn
        if merged and t[a] - t[merged[-1][1]] <= merge and np.sign(r[a]) == np.sign(r[merged[-1][0]]):
            merged[-1][1] = b
        else:
            merged.append([a, b])
    out = []
    for a, b in merged:
        ang = np.degrees(hs[b] - hs[a])
        if abs(ang) >= min_turn:
            out.append(dict(t0=float(t[a]), t1=float(t[b]), angle=round(float(ang), 1),
                            side="phải" if ang > 0 else "trái", speed_kmh=round(float(np.median(speed[ok][a:b + 1]) * 3.6), 1)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drive", required=True)
    ap.add_argument("--ubx", required=True)
    ap.add_argument("--track", required=True, help="any run of the drive (for t_gps -> video time)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-turn", type=float, default=30.0)
    ap.add_argument("--max-rate", type=float, default=30.0,
                    help="mean heading rate above this (deg/s) is not a car turning: heading noise at low speed")
    a = ap.parse_args()
    p = read_nav_pvt(a.ubx, spp_only=False)
    t = p["itow"] / 1000.0
    turns = find_turns(t, p["head_mot"], p["g_speed"], min_turn=a.min_turn)
    rows = list(csv.DictReader(open(a.track)))
    tg = np.array([float(r["t_gps"]) for r in rows])
    vs = np.array([float(r["video_s"]) for r in rows])
    keep = []
    for tr in turns:
        if tr["t1"] < tg[0] or tr["t0"] > tg[-1]:
            continue                                          # outside the video / OpenVO span
        tr["video0"], tr["video1"] = float(np.interp(tr["t0"], tg, vs)), float(np.interp(tr["t1"], tg, vs))
        tr["noise"] = bool(abs(tr["angle"]) / max(tr["t1"] - tr["t0"], 1e-3) > a.max_rate)
        keep.append(tr)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(dict(drive=a.drive, turns=keep), open(a.out, "w"), indent=1, ensure_ascii=False)
    print(f"{a.drive}: {sum(not t_['noise'] for t_ in keep)} turns >= {a.min_turn:.0f} deg "
          f"(+ {sum(t_['noise'] for t_ in keep)} rejected as heading noise, marked x)")
    for i, tr in enumerate(keep, 1):
        print(f"  {'x' if tr['noise'] else ' '}#{i:2d}  video {mmss(tr['video0'])} - {mmss(tr['video1'])}  ({tr['video1'] - tr['video0']:4.1f} s)"
              f"  rẽ {tr['side']:5s} {abs(tr['angle']):5.0f}°  ~{tr['speed_kmh']:.0f} km/h   GPS tow {tr['t0']:.1f}")


if __name__ == "__main__":
    main()
