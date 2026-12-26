"""Critical cap s_c: above it a second branch can hold a star of mass m while the first branch has reached M0.
Also its dependence on the anchor density, M0 and the nuclear pressure. Writes critical.csv"""
import csv,os
from anchored import *
def has(m,s,rm,M0,d,ne=220,n=80):
    P,E,K,pm=eos(rm*RHOS,s,[(0,0.,1.)],d); pk=peak(P,E,K,pm*3,50,100)
    if pk is None or pk[1]['M']*MU<M0: return None
    a,b=pm,pk[0]
    for _ in range(40):
        c=.5*(a+b); a,b=(a,c) if star(P,E,K,c,1e-9)['M']*MU>M0 else (c,b)
    pt=b
    for e2 in np.geomspace(.1,40,ne):
        P,E,K,_=eos(rm*RHOS,s,[(0,0.,1.),(pt-pm,e2,1.)],d); g=np.geomspace(pt*1.0005,8*s*E[-1]+3*pt,n); T=[star(P,E,K,x,1e-7) for x in g]
        ok=[bool(t and t['ok']) for t in T]
        if ok[0] or not any(ok): continue
        k=[i for i in range(n) if ok[i]]; lo=max(min(k)-1,0); hi=max(k)
        # a branch dips at its start and peaks at its end; bracket with refined edges
        a=edge(P,E,K,g[min(k)],g[lo]); b=edge(P,E,K,g[hi],g[min(hi+1,n-1)])
        if star(P,E,K,a,1e-9)['M']*MU<=m<=star(P,E,K,b,1e-9)['M']*MU: return True
    return False
def sc(m,rm,M0,d):
    a,b=.25,1.
    if not has(m,b,rm,M0,d): return None
    for _ in range(9):
        c=.5*(a+b); a,b=(a,c) if has(m,c,rm,M0,d) else (c,b)
    return .5*(a+b)
if __name__=='__main__':
    out=[]
    for m,rm,M0,d in [(1.4,1.,2.,0.),(1.4,1.5,2.,0.),(1.4,2.,2.,0.),(1.4,.75,2.,0.),(1.4,.6,2.,0.),(1.4,1.,1.95,0.),(1.4,1.,1.9,0.),(1.4,1.,2.08,0.),(1.4,1.,2.,-.15),(1.4,1.,2.,.15),(1.,1.,2.,0.),(.6,1.,2.,0.)]:
        v=sc(m,rm,M0,d); out.append([m,rm,M0,d,v]); print(*out[-1],flush=True)
    with open(os.path.join(os.path.dirname(__file__),'../results/critical.csv'),'w') as f:
        w=csv.writer(f); w.writerow('mass rho_m_over_saturation heaviest_first_branch shift_log10_nuclear_pressure critical_s'.split()); w.writerows([['' if v is None else '%.4g'%v for v in r] for r in out])
