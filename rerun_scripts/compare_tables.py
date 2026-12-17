"""Cell-by-cell comparison of regenerated LaTeX tables with the paper's tables.
    python .amp/in/scratch/compare_tables.py <paper tables dir> <rerun tables dir> [--md out.md]
Rows are keyed by their labels: a continuation row (empty first cell) takes the label of the \\multirow above it.
Values: a x 10^b counts as one number. Not counted (meta): header rows, L and n columns, event counts in brackets
(turn_per_drive), the denominator of "drives below 1" (x / 4). Categories: <=1 %, 1-5 %, >5 % relative difference."""
import os
import re
import sys

SCI = re.compile(r"(-?\d+(?:\.\d+)?)\s*\\times\s*10\^\{(-?\d+)\}")
NUM = re.compile(r"-?\d+(?:\.\d+)?")
LEN = re.compile(r"^\d+~s$")


def clean(c):
    c = c.replace("\\,", "").replace("$", "").strip()
    c = re.sub(r"\\textbf\{([^}]*)\}", r"\1", c)
    return c


def nums(c):
    """numbers in a cell; a x 10^{b} -> one float; also returns whether each one is a p-value"""
    out = []
    for m in SCI.finditer(c):
        out.append((float(m.group(1)) * 10 ** int(m.group(2)), True, None))
    rest = SCI.sub(" ", c)
    out += [(float(x), False, 10 ** -(len(x.split(".")[1]) if "." in x else 0)) for x in NUM.findall(rest)]
    # keep original order roughly: sci values are always in brackets after the ratio
    sci = [o for o in out if o[1]]
    plain = [o for o in out if not o[1]]
    return plain + sci


def rows(path, name):
    """-> {key: [(value, kind)]}, kind in value / p / meta; key = labels joined"""
    out, group, order = {}, "", 0
    paired = name.endswith("_paired.tex") and name != "k_paired.tex"
    for line in open(path, encoding="utf-8"):
        if "&" not in line or line.lstrip().startswith("%"):
            continue
        cells = [c.strip() for c in line.replace("\\\\", "").split("&")]
        first = cells[0]
        m = re.match(r"\\multirow\{[^}]*\}\{[^}]*\}\{(.*)\}$", first)
        if m:
            group = clean(m.group(1))
        elif clean(first):
            group = clean(first)
        header = "Method (median" in line or "($n$ =" in line
        labels, vals = [group], []
        for i, c in enumerate(cells[1:], start=1):
            cc = clean(c)
            if not vals and (LEN.match(cc) or not NUM.search(cc)):
                labels.append(cc)
                continue
            for j, (v, is_p, step) in enumerate(nums(c)):
                kind = "p" if is_p else "value"
                if header:
                    kind = "meta"
                elif paired and i == 2:                       # n column
                    kind = "meta"
                elif paired and "/" in cc and j == 1:          # drives below 1: denominator
                    kind = "meta"
                elif name == "turn_per_drive.tex" and "(" in cc and j == 1:  # event count in brackets
                    kind = "meta"
                elif paired and i >= 3 and "<" in cc:
                    kind = "value"
                vals.append((v, kind, step))
        key = " | ".join(x for x in labels if x) or f"row{order}"
        if header:
            key = "[header] " + key
        order += 1
        out[key] = vals
    return out


def cat(rel):
    return "le1" if rel <= 0.01 else ("1to5" if rel <= 0.05 else "gt5")


def main():
    old_dir, new_dir = sys.argv[1], sys.argv[2]
    md = sys.argv[sys.argv.index("--md") + 1] if "--md" in sys.argv else None
    detail, summ, tot = [], [], {"n": 0, "le1": 0, "1to5": 0, "gt5": 0, "p": 0, "digit": 0, "meta_diff": 0}
    for name in sorted(os.listdir(old_dir)):
        if not name.endswith(".tex"):
            continue
        if not os.path.exists(os.path.join(new_dir, name)):
            summ.append(f"| {name} | not rebuilt | | | | | | |")
            continue
        o, n = rows(os.path.join(old_dir, name), name), rows(os.path.join(new_dir, name), name)
        c = {"n": 0, "le1": 0, "1to5": 0, "gt5": 0, "p": 0, "digit": 0, "meta_diff": 0}
        detail.append(f"\n### {name}\n")
        detail.append("| Row | Paper | Rerun | Max rel. diff | Cells >5 % |")
        detail.append("|---|---|---|---|---|")
        for k, ov in o.items():
            nv = n.get(k)
            if nv is None:
                detail.append(f"| {k} | {[x[0] for x in ov]} | missing | | |")
                continue
            if len(nv) != len(ov):
                detail.append(f"| {k} | {[x[0] for x in ov]} | {[x[0] for x in nv]} | shape differs | |")
                continue
            rels, flags = [], []
            for col, ((a, kind, step), (b, _, _)) in enumerate(zip(ov, nv)):
                rel = abs(b - a) / max(abs(a), 1e-12)
                if kind == "meta":
                    if a != b:
                        c["meta_diff"] += 1
                        flags.append(f"meta col {col + 1}: {a:g}->{b:g}")
                    continue
                c["n"] += 1
                c[cat(rel)] += 1
                rels.append(rel)
                if rel > 0.05:
                    if kind == "p":
                        c["p"] += 1
                    if step is not None and abs(b - a) <= step * 1.0001:
                        c["digit"] += 1
                    flags.append(f"col {col + 1}{' (p)' if kind == 'p' else ''}: {a:g}->{b:g}")
            show = lambda v: ", ".join(f"{x[0]:g}" for x in v)
            mx = f"{max(rels) * 100:.1f} %" if rels else "-"
            detail.append(f"| {k} | {show(ov)} | {show(nv)} | {mx} | {'; '.join(flags)} |")
        for x in tot:
            tot[x] += c[x]
        summ.append(f"| {name} | {c['n']} | {c['le1']} ({100 * c['le1'] / max(c['n'], 1):.0f} %) | {c['1to5']} | "
                    f"{c['gt5']} | {c['digit']} | {c['p']} | {c['meta_diff']} |")
    head = ["| Table | Cells compared | ≤1 % | 1–5 % | >5 % | of >5 %: one last-digit step | of >5 %: p-values | L/n/header cells that differ |",
            "|---|---|---|---|---|---|---|---|"]
    summ.append(f"| **Total** | {tot['n']} | {tot['le1']} ({100 * tot['le1'] / max(tot['n'], 1):.0f} %) | "
                f"{tot['1to5']} | {tot['gt5']} | {tot['digit']} | {tot['p']} | {tot['meta_diff']} |")
    text = "\n".join(head + summ) + "\n" + "\n".join(detail)
    print(text)
    if md:
        open(md, "w").write(text + "\n")


if __name__ == "__main__":
    main()
