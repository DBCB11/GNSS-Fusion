import sys, numpy as np
def rd(p):
    t=[];ll=[];q=[]
    for l in open(p):
        if l.startswith('%'): continue
        s=l.split(); h,m,se=s[1].split(':'); t.append(round((int(h)*3600+int(m)*60+float(se))*10)); ll.append([float(s[2]),float(s[3]),float(s[4])]); q.append(int(s[5]))
    return np.array(t),np.array(ll),np.array(q)
for name,new,old in [("C","data/MyData/10092026/gps1_COM24_ppk_rtklib.pos",".amp/in/ppk_newbase_backup/C/gps1_COM24_ppk_rtklib.pos"),
                     ("D","data/MyData/030926/gps2_COM24_ppk_rtklib.pos",".amp/in/ppk_newbase_backup/D/gps2_COM24_ppk_rtklib.pos")]:
    a=rd(new); b=rd(old)
    k,ia,ib=np.intersect1d(a[0],b[0],return_indices=True)
    A=a[1][ia]; B=b[1][ib]; lat=np.radians(A[:,0])
    dN=(A[:,0]-B[:,0])*111320.0; dE=(A[:,1]-B[:,1])*111320.0*np.cos(lat); dU=A[:,2]-B[:,2]
    h=np.hypot(dE,dN)
    for lab,m in [("all",np.ones(len(k),bool)),("Q1/2 both",(a[2][ia]<=2)&(b[2][ib]<=2))]:
        print(f"{name} {lab}: n={m.sum()} mean dE {dE[m].mean():+.2f} dN {dN[m].mean():+.2f} dU {dU[m].mean():+.2f} m; horiz |d| median {np.median(h[m]):.2f} mean {h[m].mean():.2f} p90 {np.percentile(h[m],90):.2f}")
