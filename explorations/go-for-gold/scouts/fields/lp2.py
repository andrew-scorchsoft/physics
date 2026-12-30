"""Non-perturbative-domain test. mu(b)>=0 with A(t)=int dmu(b) J0(b sqrt(-t)). Subtract the known graviton pole:
A(t)=P/(1-t)+D(t); D analytic for |t|<4 (next cut at t=4m^2). Need |D(t)-a0-a1 t|<=delta*A(0) for -tm<=t<=tm, tm<4.
mu = P*K0(b) b db + nu >=0. Unknown: nu_j on a grid (scaled). Feasibility LP in (mu,d5) at fixed c3, delta."""
import numpy as np
from scipy.optimize import linprog
from scipy.special import jv,iv,k0,ive
from coeffs import F
edges=np.concatenate([np.linspace(0,8,161),np.linspace(8.1,22,140)]); bs=(edges[1:]+edges[:-1])/2; db=np.diff(edges)
bs=np.concatenate([[0],bs]);db=np.concatenate([[0],db])
def cells(t):
    """integral over cells of K0(b) b J0(b sqrt(-t)) via subgrid"""
    out=np.zeros(len(bs)); x,w=np.polynomial.legendre.leggauss(6)
    for a,b,i in zip(edges[:-1],edges[1:],range(1,len(bs))):
        y=(a+b)/2+(b-a)/2*x; f=(iv(0,y*np.sqrt(t)) if t>0 else jv(0,y*np.sqrt(-t))); out[i]=np.sum(w*k0(y)*y*f)*(b-a)/2
    return out
KW=None
def setup(tm,nt):
    th=np.pi*(np.arange(nt)+.5)/nt; t=tm*np.cos(th)
    r=2.0
    J=np.array([(ive(0,bs*np.sqrt(x))*np.exp(bs*(np.sqrt(x)-r)) if x>0 else jv(0,bs*np.sqrt(-x))*np.exp(-r*bs)) for x in t])
    k=cells(0.0)*np.exp(r*bs)   # K0 cell weights in scaled variable nu'=nu*exp(2b)
    return t,J,k
def feasible(c3,delta,S,hs=((0,0),(0,1),(1,1),(0,2)),d5fix=None):
    t,J,k=S;nb=len(bs);n=len(hs)*nb+1;nt=len(t);Au=[];bu=[];cost=np.zeros(n)
    # variables nu' = nu*exp(2b) >= -P k ; D = J@nu'
    for i,h in enumerate(hs):
        C=F[h];b=C[0]+c3*C[1]+c3**2*C[2];d=C[3]; P=b[0]
        D0=b[1]+b[2]*t;Dd=d[1]+d[2]*t;n0=b[0]+b[1];nd=d[0]+d[1]
        for sg in(1,-1):
            R=np.zeros((nt,n));R[:,i*nb:(i+1)*nb]=sg*J;R[:,-1]=-sg*Dd-delta*nd
            Au.append(R);bu.append(sg*D0+delta*n0)
    lb=np.concatenate([-(F[h][0]+c3*F[h][1]+c3**2*F[h][2])[0]*k for h in hs])
    bd=[(min(x,0.),None) for x in lb]+[(-3,3) if d5fix is None else (d5fix,d5fix)]
    r=linprog(cost,A_ub=np.vstack(Au),b_ub=np.concatenate(bu),bounds=bd,method='highs',options=dict(primal_feasibility_tolerance=1e-10))
    return r.status==0,(r.x[-1] if r.status==0 else None)
def dmin(c3,tm=3.8,nt=24,**kw):
    S=setup(tm,nt);lo,hi=-9.,0.
    if not feasible(c3,1.,S,**kw)[0]: return np.nan,None
    d=None
    for _ in range(18):
        m=(lo+hi)/2;ok,x=feasible(c3,10**m,S,**kw)
        if ok:hi=m;d=x
        else:lo=m
    return 10**hi,d
if __name__=="__main__":
    import sys;from multiprocessing import Pool
    cs=np.linspace(float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]))
    with Pool(4) as P:
        for c,r in zip(cs,P.imap(dmin,cs)): print("c3 %.4f delta %.3e d5 %s"%((c,)+r),flush=True)
