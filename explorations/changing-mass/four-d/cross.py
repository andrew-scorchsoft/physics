"""F3: first detector time at which noise (and full error) exceeds the signal envelope, for each rule. Detectors every 0.5/M from T=3."""
import numpy as np, sys
from stats import load,F,O
from blur import envelope
def go(files,r,T):
    a=[]
    off=0
    for f in files:
        b=load(O+f); b=b[b[:,0]<b[:,0].max()]; b[:,0]+=off; off=b[:,0].max()+1; a.append(b)
    a=np.concatenate(a); a=a[a[:,2]==0]; Ts=np.unique(a[:,1]); Ts=Ts[Ts>=3]
    for case,(f,s,x,_) in F.items():
        if case=='wall': w=np.loadtxt(O+f"wall_T{T}.txt"); td,tr=w[:,0],w[:,1]
        else: w=np.loadtxt(O+f"avg_r{r}_T{T}_{case}.txt"); td,tr=w[:,0],w[:,1]
        env=envelope(td,tr,1.2); out=[]
        for c in (f,s)+((x,) if x else ()):
            nr=[];er=[]
            for t in Ts:
                z=a[a[:,1]==t][:,3+c]; i=np.argmin(abs(td-t)); nr.append(z.std()/env[i]); er.append(np.sqrt(np.mean((z-tr[i])**2))/env[i])
            nr,er=np.array(nr),np.array(er); p=lambda v:("%.1f"%Ts[np.argmax(v>1)]) if (v>1).any() else ">%g"%Ts[-1]
            out.append(f"noise {p(nr):>5s} error {p(er):>5s} worst noise/env {nr.max():7.2f}, at the end {nr[-1]:7.2f}")
        print(f"rho={r:2d} webs {off:.0f} {case:6s} | frozen: {out[0]} | step: {out[1]}"+(f" | fixed: {out[2]}" if x else ""))
if __name__=="__main__":
    go(['r1T8.txt'],1,8); go(['r4T8.txt'],4,8); go(['r8T8.txt'],8,8); go(['r16T8.txt'],16,8); go(['r1T12.all'],1,12); go(['r1T16.txt'],1,16); go(['r1T20.txt'],1,20)
