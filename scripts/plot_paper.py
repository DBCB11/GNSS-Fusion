"""
Figures of the main paper (window + OpenVO, no screening). Tracks of EKF + SPP, EKF + SPP + raw OpenVO and the
proposed method against the reference for simulated outages at turns; paired scatter; map of the drives.
Errors come from the turn_stress.py score files of results_test/CARRY/c3 and results_test/STRESS_V3C.

    python scripts/plot_paper.py --out paper/figs
"""
import argparse
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_rtk import en_diff, read_pos  # noqa: E402
from stress_events import rtk_on  # noqa: E402

C3, V3C = "results_test/CARRY/c3", "results_test/STRESS_V3C"
DRIVES = {"23102026": "A", "16102026": "B", "10092026_g1": "C", "03092026_g2": "D"}
INK, MUTED, GRID, REFC = "#0b0b0b", "#52514e", "#e4e6ea", "#52514e"
# key, label, colour, root, config
CFG = [("ekf", "EKF + SPP/Doppler", "#a3a7ae", V3C, "E_spp"),
       ("ekfvo", "EKF + SPP/Doppler + raw OpenVO", "#c9a227", V3C, "E_spp_vo"),
       ("prop", "Proposed", "#eb6834", C3, "S3_vofix")]
# k = 1 satellite for 30 s (same intervals as the 30 s turn outages, run dirs K1_T30_g0)
CFG_K1 = [("ekf", "EKF + SPP/Doppler", "#a3a7ae", V3C, "E_spp"),
          ("novo", "Window without VO", "#3f7fbf", C3, "S1_gnss_only"),
          ("prop", "Proposed", "#eb6834", C3, "S3_vofix")]
SHORT = {"ekf": "EKF", "ekfvo": "EKF+VO", "novo": "no VO", "prop": "proposed"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": MUTED,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titlecolor": INK})


def mmss(s):
    s = int(s)
    return f"{s // 60:02d}:{s % 60:02d}"


def track(d):
    rows = list(csv.DictReader(open(os.path.join(d, "track.csv"))))
    f = lambda k: np.array([float(r[k]) for r in rows])  # noqa: E731
    return f("t_gps"), f("lat"), f("lon"), f("video_s")


def errors(cfgs=CFG, suffix=""):
    err = {}
    for _, _, _, root, cfg in cfgs:
        J = json.load(open(f"{root}/stress_v3_eval{suffix}.json"))["pooled_events"]
        for kind in J:
            for L in J[kind]:
                for p in J[kind][L].get(cfg, []):
                    err[(kind, L, p["drive"], p["no"], cfg)] = p["end_err"]
    return err


def median_event(err, kind, L, base, prop="S3_vofix"):
    """(drive, no) whose paired ratio proposed / base is closest to the median ratio over all events:
    a representative event, not a selected one."""
    ks = [(k[2], k[3]) for k in err if k[0] == kind and k[1] == str(L) and k[4] == prop
          and (kind, str(L), k[2], k[3], base) in err]
    r = np.array([err[(kind, str(L), d, n, prop)] / err[(kind, str(L), d, n, base)] for d, n in ks])
    i = int(np.argmin(np.abs(r - np.median(r))))
    print(f"   median event {kind} {L} s vs {base}: {ks[i]} ratio {r[i]:.2f} (median {np.median(r):.2f}, n = {len(r)})")
    return ks[i]


def collect(kind, L, err, drives=None, nos=None, cfgs=CFG, runpre=""):
    out = []
    for drive, label in DRIVES.items():
        if drives and drive not in drives:
            continue
        evj = json.load(open(f"{C3}/{drive}/events.json"))
        ref = read_pos(evj["ref"])
        good, _, _ = rtk_on(ref, ref["t"], evj["ref_max_sigma"])
        runs = {r: v for r, v in evj["runs"].items() if r.startswith(f"{kind[0].upper()}{L}_")}
        turns = {e["no"]: e for e in evj["turn"][str(L)]}
        for e in evj[kind][str(L)]:
            if nos and e["no"] not in nos:
                continue
            if (kind, str(L), drive, e["no"], "S3_vofix") not in err:
                continue
            s0, s1 = e["s0"], e["s1"]
            run = next(r for r, v in runs.items() if f"{s0}-{s1}" in v.split(","))
            m = good & (ref["t"] >= s0 - 10) & (ref["t"] <= s1 + 10)
            if m.sum() < 3:
                continue
            lat0, lon0 = ref["lat"][m][0], ref["lon"][m][0]
            RE, RN = en_diff(ref["lat"][m], ref["lon"][m], lat0, lon0)
            rec = dict(drive=label, no=e["no"], s0=s0, s1=s1, ref=(ref["t"][m], RE, RN),
                       angle=turns[e["no"]]["angle"] if kind == "turn" else None)
            for key, _, _, root, cfg in cfgs:
                t, la, lo, vs = track(f"{root}/{drive}/{runpre}{run}/{cfg}")
                w = (t >= s0 - 10) & (t <= s1 + 10)
                E, N = en_diff(la[w], lo[w], lat0, lon0)
                rec[key] = (t[w], E, N)
                rec[key + "_err"] = err.get((kind, str(L), drive, e["no"], cfg), np.nan)
                rec["video0"] = float(np.interp(s0, t, vs))
            out.append(rec)
    return out


def panel(ax, r, cfgs=CFG):
    s0, s1 = r["s0"], r["s1"]
    t, E, N = r["ref"]
    ax.plot(E, N, ".", color=REFC, ms=2.5, alpha=0.35, zorder=1)
    # REBUILT 14/12/2026 (lines ~111-166 of the original were not printed): same look as the paper's figures
    for key, label, col, _, _ in cfgs:
        tt, E_, N_ = r[key]
        pre, inn = tt < s0, (tt >= s0) & (tt <= s1)
        ax.plot(E_[pre], N_[pre], "--", color=col, lw=1.4, zorder=2)
        ax.plot(E_[inn], N_[inn], "-", color=col, lw=2.0, zorder=3)
        if inn.any():
            ax.plot(E_[inn][-1], N_[inn][-1], "o", color=col, ms=5, zorder=4)
    tt, E_, N_ = r[cfgs[-1][0]]
    k = int(np.argmin(np.abs(tt - s0)))
    ax.plot(E_[k], N_[k], "s", mfc="white", mec=INK, ms=7, mew=1.3, zorder=5)
    head_ = f"{r['drive']} #{r['no']} · video {mmss(r['video0'] + 5)}"
    if r["angle"] is not None:
        head_ += f" · turn {abs(r['angle']):.0f}°"
    errs = " · ".join(f"{SHORT[key]} {r[key + '_err']:.0f}" for key, *_ in cfgs) + " m"
    ax.set_title(head_ + "\n" + errs, fontsize=8, loc="left")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(color=GRID, lw=0.6)
    ax.tick_params(labelsize=7)
    ax.set_xlabel("East (m)", fontsize=7.5)
    ax.set_ylabel("North (m)", fontsize=7.5)


def legend(fig, ncol=3, fs=7.5, cfgs=CFG, what="outage"):
    h = [Line2D([], [], ls="", marker="o", color=REFC, ms=4, label="Reference")]
    h += [Line2D([], [], color=col, lw=2, label=label) for _, label, col, _, _ in cfgs]
    h += [Line2D([], [], color=MUTED, ls="--", lw=1.2, label=f"10 s before the {what}"),
          Line2D([], [], ls="", marker="s", mfc="white", mec=INK, ms=6, label=f"{what.capitalize()} start"),
          Line2D([], [], ls="", marker="o", color=REFC, ms=5, label=f"{what.capitalize()} end")]
    fig.legend(handles=h, loc="lower center", ncol=ncol, frameon=False, fontsize=fs)


def example(err, path, kind="turn", L=30, drive=None, no=None, cfgs=CFG, runpre="", what="outage"):
    r = collect(kind, L, err, drives=[drive] if drive else None, nos=[no] if no else None, cfgs=cfgs, runpre=runpre)[0]
    fig, ax = plt.subplots(figsize=(3.5, 3.9))
    panel(ax, r, cfgs)
    legend(fig, ncol=2, fs=6.5, cfgs=cfgs, what=what)
    fig.tight_layout(rect=(0, 0.2, 1, 1))
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print("->", path)


def grid(evs, path, ncol=3):
    nrow = -(-len(evs) // ncol)
    fig, axs = plt.subplots(nrow, ncol, figsize=(2.6 * ncol, 2.7 * nrow + 0.7), squeeze=False)
    for ax, r in zip(axs.ravel(), evs):
        panel(ax, r)
    for ax in axs.ravel()[len(evs):]:
        ax.axis("off")
    legend(fig, ncol=6, fs=7)
    fig.tight_layout(rect=(0, 0.5 / (2.7 * nrow + 0.7), 1, 1))
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print("->", path)


def scatter(err, path):
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))
    for ax, base, lab in zip(axs, ("E_spp", "E_spp_vo"), ("EKF + SPP/Doppler", "EKF + SPP/Doppler + raw OpenVO")):
        for kind, col, size in (("straight", "#a3a7ae", 12), ("turn", "#eb6834", 18)):
            ks = [(k[1], k[2], k[3]) for k in err if k[0] == kind and k[4] == "S3_vofix"]
            a = np.array([err.get((kind, *k, base), np.nan) for k in ks])
            b = np.array([err[(kind, *k, "S3_vofix")] for k in ks])
            ok = np.isfinite(a)
            a, b = a[ok], b[ok]
            ax.scatter(a, b, s=size, color=col, edgecolor="white", lw=0.5, zorder=3 if kind == "turn" else 2,
                       label=f"{'Turns' if kind == 'turn' else 'Straight'}: n = {len(a)}, "
                             f"proposed lower in {np.mean(b < a) * 100:.0f}%")
        lim = [1, 2000]
        ax.plot(lim, lim, color=MUTED, lw=0.8, ls="--")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_xlabel(f"{lab}, end-of-outage error (m)", fontsize=8)
        ax.set_ylabel("Proposed, end-of-outage error (m)", fontsize=8)
        ax.grid(color=GRID, lw=0.6)
        ax.legend(frameon=False, loc="upper left", fontsize=6.5)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print("->", path)


def drive_map(path):
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[2.2, 1, 1])
    axes = {"23102026": fig.add_subplot(gs[0, 0]), "03092026_g2": fig.add_subplot(gs[0, 1]),
            "16102026": fig.add_subplot(gs[1, :]), "10092026_g1": fig.add_subplot(gs[2, :])}
    for drive, lab in DRIVES.items():
        ax = axes[drive]
        evj = json.load(open(f"{C3}/{drive}/events.json"))
        ref = read_pos(evj["ref"])
        good, _, _ = rtk_on(ref, ref["t"], evj["ref_max_sigma"])
        ref = {k: v[good] for k, v in ref.items() if isinstance(v, np.ndarray) and len(v) == len(good)}
        lat0, lon0 = np.nanmedian(ref["lat"]), np.nanmedian(ref["lon"])
        E, N = en_diff(ref["lat"], ref["lon"], lat0, lon0)
        ax.plot(E / 1000, N / 1000, ".", ms=0.6, color="#a3a7ae")
        for e in evj["turn"]["30"]:
            k = np.argmin(np.abs(ref["t"] - (e["s0"] + 5)))
            ax.plot(E[k] / 1000, N[k] / 1000, "o", ms=3.5, mfc="#eb6834", mec="white", mew=0.5)
        ax.set_aspect("equal", adjustable="datalim")
        ax.set_title(f"Drive {lab}", fontsize=8, loc="left")
        ax.grid(color=GRID, lw=0.5)
        ax.tick_params(labelsize=6)
        ax.set_xlabel("East (km)", fontsize=7)
        ax.set_ylabel("North (km)", fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print("->", path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="paper/figs")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    err = errors()
    drive_map(f"{a.out}/fig2_drives.png")
    # representative events: paired ratio closest to the median of all events
    d, n = median_event(err, "turn", 30, "E_spp")
    example(err, f"{a.out}/fig3_turn_example.png", drive=d, no=n)
    scatter(err, f"{a.out}/fig4_paired_scatter.png")
    errk = errors(CFG_K1, "_K1")
    d, n = median_event(errk, "turn", 30, "S1_gnss_only")
    example(errk, f"{a.out}/fig_k1_example.png", drive=d, no=n, cfgs=CFG_K1, runpre="K1_",
            what="1-satellite interval")
    # failure case of Sec. VI: changing yaw-rate bias, drive A, 60 s, event #7
    example(err, f"{a.out}/fig6_driveA_event7.png", L=60, drive="23102026", no=7)


if __name__ == "__main__":
    main()
