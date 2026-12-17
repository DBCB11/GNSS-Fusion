"""
LaTeX tables of the main paper from results_test/CARRY/paper_tables.json (scripts/paper_tables.py).

    python scripts/paper_tex_tables.py --json results_test/CARRY/paper_tables.json --out paper/tables
"""
import argparse
import json
import os

SYS = ["EKF + SPP", "EKF + SPP + raw OpenVO", "EKF + SPP + OpenVO + turn gain", "Window - VO", "EKF-same-models",
       "Proposed"]
ABL = ["- turn gain", "- heading hold", "- scale/bias holds", "raw OpenVO (no corrections)", "- carry-over prior"]
LABEL = {"EKF + SPP": "EKF + SPP/Doppler", "EKF + SPP + raw OpenVO": "EKF + SPP/Doppler + raw OpenVO",
         "EKF + SPP + OpenVO + turn gain": "EKF + SPP/Doppler + OpenVO + turn gain", "Window - VO": "Window $-$ VO",
         "EKF-same-models": "EKF-same-models", "Proposed": "\\textbf{Proposed}",
         "- turn gain": "Proposed $-$ turn gain", "- heading hold": "Proposed $-$ heading hold",
         "- scale/bias holds": "Proposed $-$ all holds (scale, bias, heading)",
         "raw OpenVO (no corrections)": "Proposed, raw OpenVO (no corrections)",
         "- carry-over prior": "Proposed $-$ carry-over prior"}
LS = ["10", "30", "60"]


def f(v):
    return f"{v:.0f}" if v >= 100 else f"{v:.1f}"


def pfmt(p):
    if p >= 0.01:
        return f"{p:.2f}"
    m, e = f"{p:.1e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def ns(blk):
    return blk["summary"]["Proposed"]["n"]


def outage_table(R, kind, rows, path):
    """median / p95 per length"""
    B = R["outage"][kind]
    head = " & ".join(f"{L}~s ($n$ = {ns(B[L])})" for L in LS)
    out = [f"Method (median / p95, m) & {head} \\\\", "\\midrule"]
    for m in rows:
        cells = []
        for L in LS:
            s = B[L]["summary"].get(m)
            if s is None:
                cells.append("--")
                continue
            c = f"{f(s['med'])} / {f(s['p95'])}"
            if s["n"] != ns(B[L]):
                c += f" ({s['n']})"
            cells.append(c)
        out.append(f"{LABEL[m]} & " + " & ".join(cells) + " \\\\")
        if m == "Proposed" and rows is not SYS:
            out.append("\\midrule")
    open(path, "w").write("\n".join(out) + "\n")


def paired_table(R, key, kind, Ls, rows, path):
    out = []
    for m in rows:
        first = True
        for L in Ls:
            p = R[key][kind][L]["paired"].get(m)
            if p is None:
                continue
            name = f"\\multirow{{{len(Ls)}}}{{3.2cm}}{{{LABEL[m]}}}" if first else ""
            W = f"{p['W']:.0f}" if p["W"] is not None else "--"
            out.append(f"{name} & {L}~s & {p['n']} & {p['ratio']:.2f} & [{p['ev_ci'][0]:.2f}, {p['ev_ci'][1]:.2f}] & "
                       f"[{p['cl_ci'][0]:.2f}, {p['cl_ci'][1]:.2f}] & {W} & {pfmt(p['p'])} & "
                       f"{p['drives_below']} / {p['n_drives']} & {p['ratio_noA']:.2f} \\\\")
            first = False
        out.append("\\midrule")
    open(path, "w").write("\n".join(out[:-1]) + "\n")


def per_drive_table(R, kind, path):
    rows = ["EKF + SPP", "EKF + SPP + raw OpenVO", "EKF + SPP + OpenVO + turn gain", "Window - VO", "EKF-same-models",
            "Proposed"]
    out = []
    for L in LS:
        B = R["outage"][kind][L]["summary"]
        for i, m in enumerate(rows):
            pd = B[m]["per_drive"]
            name = f"\\multirow{{{len(rows)}}}{{*}}{{{L}~s}}" if i == 0 else ""
            cells = []
            for d in ("A", "B", "C", "D", "BCD"):
                if d not in pd:
                    cells.append("--")
                    continue
                c = f(pd[d]["med"])
                if i == 0 or pd[d]["n"] != R["outage"][kind][L]["summary"]["EKF + SPP"]["per_drive"][d]["n"]:
                    c += f" ({pd[d]['n']})"
                cells.append(c)
            out.append(f"{name} & {LABEL[m]} & " + " & ".join(cells) + " \\\\")
        out.append("\\midrule")
    open(path, "w").write("\n".join(out[:-1]) + "\n")


def k_table(R, path):
    rows = ["EKF + SPP", "EKF + SPP + raw OpenVO", "Window - VO", "EKF-same-models", "- carry-over prior", "Proposed"]
    out = []
    for kind, lab in (("turn", "Turn"), ("straight", "Straight")):
        for m in rows:
            cells = []
            for k in ("K3", "K2", "K1"):
                s = R[k][kind]["30"]["summary"].get(m)
                cells.append("--" if s is None else f"{f(s['med'])} / {f(s['p95'])}")
            out.append(f"{lab} & {LABEL[m]} & " + " & ".join(cells) + " \\\\")
            lab = ""
        out.append("\\midrule")
    open(path, "w").write("\n".join(out[:-1]) + "\n")


def k_paired(R, path):
    rows = ["EKF + SPP", "Window - VO", "EKF-same-models", "- carry-over prior"]
    out = []
    for m in rows:
        cells = []
        for k in ("K3", "K2", "K1"):
            p = R[k]["turn"]["30"]["paired"].get(m)
            cells.append("--" if p is None else f"{p['ratio']:.2f} ({pfmt(p['p'])})")
        out.append(f"{LABEL[m]} & " + " & ".join(cells) + " \\\\")
    open(path, "w").write("\n".join(out) + "\n")


def normal_table(R, path):
    N = R["normal"]
    out = []
    for m in SYS + ABL:
        if m not in N:
            continue
        cells = [f"{N[m][d]['median']:.2f} / {N[m][d]['p95']:.1f}" if d in N[m] else "--" for d in "ABCD"]
        out.append(f"{LABEL[m]} & " + " & ".join(cells) + " \\\\")
        if m == "Proposed":
            out.append("\\midrule")
    open(path, "w").write("\n".join(out) + "\n")
    n = {d: N["Proposed"][d]["n"] for d in "ABCD"}
    open(path.replace(".tex", "_n.tex"), "w").write(
        " & ".join(f"{d} ($n$ = {n[d]})" for d in "ABCD") + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="results_test/CARRY/paper_tables.json")
    ap.add_argument("--out", default="paper/tables")
    a = ap.parse_args()
    R = json.load(open(a.json))
    os.makedirs(a.out, exist_ok=True)
    outage_table(R, "turn", SYS, f"{a.out}/turn_summary.tex")
    outage_table(R, "straight", SYS, f"{a.out}/straight_summary.tex")
    outage_table(R, "turn", ["Proposed"] + ABL, f"{a.out}/turn_ablation.tex")
    paired_table(R, "outage", "turn", LS, SYS[:-1], f"{a.out}/turn_paired.tex")
    paired_table(R, "outage", "turn", LS, ABL, f"{a.out}/turn_ablation_paired.tex")
    paired_table(R, "outage", "straight", LS, SYS[:-1], f"{a.out}/straight_paired.tex")
    per_drive_table(R, "turn", f"{a.out}/turn_per_drive.tex")
    k_table(R, f"{a.out}/k_summary.tex")
    k_paired(R, f"{a.out}/k_paired.tex")
    normal_table(R, f"{a.out}/normal.tex")
    print("->", a.out)


if __name__ == "__main__":
    main()
