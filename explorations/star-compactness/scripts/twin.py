# Counterexample test: crust-like soft polytrope + density jump + stiff core, all c_s^2<=1. eps in units of trans density.
import numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
def fam(a):
    pt,G,jump,c2=a          # eps=(p/K)^(1/G)+p/(G-1) with rest density 1 at p=pt; jump = d eps/eps_t
    et=1+pt/(G-1)
    def eps(p): 
        if p<pt: return (max(p,0)/pt)**(1/G)+p/(G-1)
        return et*(1+jump)+(p-pt)/c2
    cs=G*pt/(et+pt)
    if cs>1: return None
    def star(pc):
        def rhs(r,y):
            p,m=y;e=eps(p);return [-(e+p)*(m+4*np.pi*r**3*p)/(r*(r-2*m)),4*np.pi*r*r*e]
        P0,M0,R0=pc,None,None
        segs=[pt,0] if pc>pt else [0]
        r0=1e-4;y=[pc,4*np.pi/3*r0**3*eps(pc)];r=r0
        for tgt in segs:
            t=tgt if tgt>0 else 1e-9*pt
            ev=lambda r,y,t=t:y[0]-t;ev.terminal=True;ev.direction=-1
            s=solve_ivp(rhs,(r,20),y,events=ev,rtol=1e-8,atol=1e-13)
            r=s.t[-1];y=[t*(1-1e-10),s.y[1,-1]]
        return y[1],r
    lo=np.geomspace(pt*.02,pt*.9999,25);hi=pt*np.geomspace(1.0001,80,60)
    L=np.array([star(p) for p in lo]);H=np.array([star(p) for p in hi])
    return a,lo,L,hi,H
def summ(o):
    a,lo,L,hi,H=o;C=H[:,0]/H[:,1];CL=L[:,0]/L[:,1]
    d=np.diff(H[:,0]); i=np.where(d>0)[0]
    if not len(i) or np.any(np.diff(L[:,0])<=0): return None
    disconnected=d[0]<0
    k=np.where(d>0)[0].max()+1  # second maximum
    if not disconnected: return None
    return a,L[-1,0],CL[-1],H[k,0],C[k]
if __name__=='__main__':
    T=[(p,G,j,1.) for p in (.03,.06,.1,.15,.2,.25) for G in (2.,2.5,3.) for j in (.6,.8,1.,1.3)]
    with ProcessPoolExecutor(3) as ex: R=[summ(o) for o in ex.map(fam,T) if o]
    R=[r for r in R if r];bad=[r for r in R if r[3]<r[1] and r[4]>r[2]]
    print(len(T),'models,',len(R),'with a separate second family,',len(bad),'where the heaviest star is NOT the most compact')
    for r in bad[:12]: print('pt/rho=%.2f G=%.1f jump=%.1f c2=%.0f'%r[0],'| heaviest M=%.4f C=%.4f | second family top M=%.4f C=%.4f'%r[1:])
