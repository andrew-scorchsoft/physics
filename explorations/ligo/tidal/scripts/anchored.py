"""Least Lambda at a given mass when matter is ordinary nuclear matter up to rho_m, then only 0<=dp/deps<=s.
Nuclear matter: SLy crust and first core piece, piecewise polytropes of Read et al. 0812.2163 (Tables II, III).
Units: eps in 1e15 g/cm^3 (c=1). 'one' = a single jump at rho_m sized to give the heaviest star M0 (Zhao-Lattimer, Drischler et al.).
'two' = no jump at rho_m, slope s until the star weighs M0, then a jump and slope s again: a second stable branch."""
import numpy as np
from love import *
MU=24.8447; RHOS=0.27 # solar masses per mass unit; saturation in 1e15 g/cm^3
C2=8.98755e20
def sly(rho_m,dlogp1=0.,n=34):
    """Table of (p,eps) up to rho_m; dlogp1 shifts log10 of the pressure at 10^14.7 g/cm^3."""
    K=[6.80110e-9,1.06186e-6,5.32697e1,3.99874e-8];G=[1.58425,1.28733,.62223,1.35692];b=[2.44034e7,3.78358e11,2.62780e12]
    p1=10**(34.384+dlogp1); G1=3.005; K1=p1/C2/(10**14.7)**G1
    x=(K[3]/K1)**(1/(G1-G[3])); K=K+[K1];G=G+[G1];b=b+[x]
    a=[0.]
    for i in range(4): r=b[i]; a.append(a[-1]+K[i]*r**(G[i]-1)/(G[i]-1)-K[i+1]*r**(G[i+1]-1)/(G[i+1]-1))
    r=np.geomspace(1e10,rho_m*1e15,n); i=np.searchsorted(b,r); K,G,a=map(np.array,(K,G,a))
    p=K[i]*r**G[i]; e=(1+a[i])*r+p/(G[i]-1); p=p/1e15; e=e/1e15; p[0]=0.
    return p,e
def eos(rho_m,s,jumps,dlogp1=0.):
    """jumps: list of (pressure above p_m, energy jump, slope factor k*s>=1)."""
    p,e=sly(rho_m,dlogp1); k=np.diff(e)/np.diff(p); P=list(p[:-1]);E=list(e[:-1]);K=list(k); pm,em=p[-1],e[-1]; pr,er,kr=pm,em,None
    for dp,de,f in jumps:
        q=pm+dp; er=er+(kr*(q-pr) if kr else 0)+de; pr=q; kr=f/s; P.append(q);E.append(er);K.append(kr)
    return np.array(P),np.array(E),np.array(K),pm
def seq(P,E,K,p0,p1,n=160,tol=1e-7):
    g=np.geomspace(p0,p1,n); return g,[star(P,E,K,x,tol) for x in g]
def branches(P,E,K,lo=.01,hi=300.,n=260,tol=1e-7):
    """Stable runs: list of lists of (pc,M,Lambda,C). M in suns."""
    g,S=seq(P,E,K,lo,hi,n,tol); out=[];cur=[]
    for x,r in zip(g,S):
        if r and r['ok']: cur.append((x,r['M']*MU,r['L'],r['C']))
        elif cur: out.append(cur);cur=[]
    if cur: out.append(cur)
    return out
def edge(P,E,K,a,b,tol=1e-9):
    for _ in range(40):
        m=(a*b)**.5; r=star(P,E,K,m,tol)
        if r and r['ok']: a=m
        else: b=m
    return a
def lam_at(P,E,K,br,m,tol=1e-9):
    """Lambda at mass m on branch br (list), refined; None if the branch misses m."""
    for u,v in zip(br,br[1:]):
        if (u[1]-m)*(v[1]-m)<=0:
            a,b=u[0],v[0]; up=v[1]>u[1]
            for _ in range(36):
                c=(a*b)**.5; r=star(P,E,K,c,tol); 
                if (r['M']*MU<m)==up: a=c
                else: b=c
            return star(P,E,K,a,tol)
    return None
def peak(P,E,K,lo,hi,n=120):
    """First peak above lo."""
    prev=None
    for x in np.geomspace(lo,hi,n):
        r=star(P,E,K,x,1e-8)
        if not(r and r['ok']): 
            if prev is None: return None
            a=edge(P,E,K,prev,x); return a,star(P,E,K,a,1e-9)
        prev=x
def after(m,s,rho_m,J,p0,d=0.,n=120):
    """Stable stars with central pressure above p0: heaviest mass, and the star of mass m with least Lambda."""
    P,E,K,pm=eos(rho_m,s,J,d); e2=max(E[-1],.2); g,S=seq(P,E,K,p0*1.0001,12*s*e2+3*p0,n)
    runs=[];cur=[]
    for i,r in enumerate(S):
        if r and r['ok']: cur.append(i)
        elif cur: runs.append(cur);cur=[]
    if cur: runs.append(cur)
    top=0.;best=None
    for c in runs:
        a=edge(P,E,K,g[c[0]],g[c[0]-1]) if c[0]>0 else g[c[0]]
        b=edge(P,E,K,g[c[-1]],g[c[-1]+1]) if c[-1]<n-1 else g[c[-1]]
        G=[a]+[g[i] for i in c]+[b]; Q=[star(P,E,K,x,1e-9) for x in G]; br=[(x,r['M']*MU) for x,r in zip(G,Q)]
        top=max(top,max(x[1] for x in br)); r=lam_at(P,E,K,br,m)
        if r and (best is None or r['L']<best['L']): best=r
    return top,best
def floor_one(m,M0,s,rho_m,d=0.):
    """One jump, at rho_m, as large as a heaviest mass of M0 allows. Any branch counts."""
    P,E,K,pm=eos(rho_m,s,[(0,0.,1.)],d)
    if after(m,s,rho_m,[(0,0.,1.)],pm,d)[0]<M0: return None
    a,b=0.,8.
    for _ in range(36):
        c=.5*(a+b); a,b=(c,b) if after(m,s,rho_m,[(0,c,1.)],pm,d)[0]>=M0 else (a,c)
    r=after(m,s,rho_m,[(0,a,1.)],pm,d)[1]; return r and dict(r,de=a)
def floor_two(m,M0,s,rho_m,d=0.,de1=0.):
    """M0 is reached before the second jump (which follows as soon as M0 is reached). Minimise over the jump."""
    P,E,K,pm=eos(rho_m,s,[(0,de1,1.)],d); pk=peak(P,E,K,pm*1.02,50)
    if pk is None or pk[1]['M']*MU<M0: return None
    a,b=pm,pk[0]
    for _ in range(45):
        c=.5*(a+b); a,b=(a,c) if star(P,E,K,c,1e-9)['M']*MU>M0 else (c,b)
    pt=b
    def F(le):
        r=after(m,s,rho_m,[(0,de1,1.),(pt-pm,np.exp(le),1.)],pt,d)[1]; return r['L'] if r else np.inf
    G=np.linspace(np.log(.02),np.log(60),400); v=[F(x) for x in G]; i=int(np.argmin(v))
    if not np.isfinite(v[i]): return None
    a,b=G[max(i-1,0)],G[min(i+1,399)]
    for _ in range(40):
        c,e=a+.382*(b-a),a+.618*(b-a); a,b=(a,e) if F(c)<F(e) else (c,b)
        if b-a<1e-7: break
    x=min((a,b,.5*(a+b),G[i]),key=F); r=after(m,s,rho_m,[(0,de1,1.),(pt-pm,np.exp(x),1.)],pt,d)[1]
    return dict(r,pt=pt,e2=np.exp(x))
if __name__=='__main__':
    import csv,os,sys
    out=[]
    for s in (1.,.7,.5,1/3):
        for rm in (1.,1.5,2.):
            for M0 in (2.0,):
                for m in (1.0,1.4,1.8):
                    o=floor_one(m,M0,s,rm*RHOS); t=floor_two(m,M0,s,rm*RHOS)
                    row=[s,rm,M0,m]+[o['L'] if o else None,o['C'] if o else None,t['L'] if t else None,t['C'] if t else None,t['pt'] if t else None,t['e2'] if t else None]
                    out.append(row); print(*[None if x is None else round(float(x),4) for x in row],flush=True)
    with open(os.path.join(os.path.dirname(__file__),'../results/anchored.csv'),'w') as f:
        w=csv.writer(f); w.writerow('s rho_m_over_saturation heaviest_mass mass Lambda_one_branch C_one_branch Lambda_two_branch C_two_branch p_transition_1e15 jump_1e15'.split()); w.writerows([['' if v is None else '%.6g'%v for v in r] for r in out])
