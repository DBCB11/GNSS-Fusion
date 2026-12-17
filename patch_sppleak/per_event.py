import json, sys
runs=[l.split() for l in open(".amp/in/scratch/sppleak/runs.txt")]
def ev(root):
    J=json.load(open(f"{root}/stress_v3_eval.json"))["per_drive"]; return J
U=ev("results_test/CARRY/c3"); F=ev("results_test/SPPLEAK_FIX/c3")
print("| drive | run | config | event | unpatched end err (m) | patched (m) | diff (m) |"); print("|---|---|---|---|---|---|---|")
tot=[]
for d,r,c in runs:
    kind={"T":"turn","S":"straight"}[r[0]]; L=r[1:3]
    s0s={float(x.split("-")[0]) for x in json.load(open(f"results_test/CARRY/c3/{d}/events.json"))["runs"][r].split(",")}
    def get(J):
        return {p["no"]:p["end_err"] for p in J.get(d,{}).get(kind,{}).get(L,{}).get(c,{}).get("per_event",[]) if any(abs(p["s0"]-s)<1e-3 for s in s0s)}
    u,f=get(U),get(F)
    for no in sorted(set(u)|set(f)):
        a,b=u.get(no),f.get(no); dd=None if a is None or b is None else round(b-a,2)
        tot.append(dd); print(f"| {d} | {r} | {c} | {kind} {L}s #{no} | {a} | {b} | {dd} |")
z=[x for x in tot if x is not None]
print(f"\nevents {len(tot)}, changed |d|>0.01 m: {sum(abs(x)>0.01 for x in z)}, |d|>1 m: {sum(abs(x)>1 for x in z)}, max |d| {max(map(abs,z)):.2f} m")
