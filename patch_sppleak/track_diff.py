import csv, json, numpy as np
for l in open(".amp/in/scratch/sppleak/runs.txt"):
    d,r,c=l.split()
    def ld(root):
        R=list(csv.DictReader(open(f"{root}/{d}/{r}/{c}/track.csv")))
        return np.array([[float(x["t_gps"]),float(x["lat"]),float(x["lon"])] for x in R])
    a,b=ld("results_test/CARRY/c3"),ld("results_test/SPPLEAK_FIX/c3")
    ev=[tuple(map(float,s.split("-"))) for s in json.load(open(f"results_test/CARRY/c3/{d}/events.json"))["runs"][r].split(",")]
    dm=np.hypot((a[:,1]-b[:,1])*111320,(a[:,2]-b[:,2])*111320*np.cos(np.radians(a[:,1])))
    diff=dm>0.01; t=a[:,0]
    inout=np.zeros(len(t),bool)
    for s0,s1 in ev: inout|=(t>=s0)&(t<s1)
    print(f"{d} {r} {c}: epochs differing {diff.sum()} (in outage {np.sum(diff&inout)}), max {dm.max():.1f} m" + (f", first diff t={t[diff][0]:.1f}" if diff.any() else ""))
