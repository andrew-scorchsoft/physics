"""Centres of any charge (black holes with I4>0 on the BPS branch, or fluxed D6 primitives).  Denef equations <G_a,H_a>=0 solved for h.
Compare: matrix criterion Mcal>=0 (three SL(2) choices), semidefinite relaxation, and I4>0, I4>|omega|^2 on sampled points."""
import numpy as np,sys,time
from collections import Counter
from core import *
def bps(rng,s=1.):
    z=rng.normal(size=3)*s+1j*np.exp(rng.normal(size=3)*s); c=np.exp(2j*np.pi*rng.random())*np.exp(rng.normal())
    return (c*np.einsum('a,b,c',[z[0],1],[z[1],1],[z[2],1])).real
E8=np.eye(8).reshape(8,2,2,2)
def sample(rng,n,pbh,s=.7):
    X=rng.normal(size=(n,3))*10**rng.uniform(-1.5,1); 
    if rng.random()<.4: X*=10**rng.uniform(-1,1,(n,1))
    Gs=[bps(rng,s) if rng.random()<pbh else d6(rng.choice([-2,-1,1,2]),rng.normal(size=3)) for _ in range(n)]
    r=dist(X); A=np.array([[symp(G,e) for e in E8] for G in Gs]); b=-np.array([sum(symp(Gs[a],Gs[c])/r[a,c] for c in range(n) if c!=a) for a in range(n)])
    h0,_,rk,_=np.linalg.lstsq(A,b,rcond=None); _,_,Vt=np.linalg.svd(A); ker=Vt[rk:]
    for _ in range(30):
        h=(h0+ker.T@rng.normal(size=len(ker))*10**rng.uniform(-1,1)*max(np.abs(h0).max(),1e-3)).reshape(2,2,2)
        if all(np.linalg.eigvalsh(T(h,h,f)).min()>0 for f in range(3)): return Gs,h,X
    return None
def sdp(Gs,h,X,skew=True):
    """max t: Z(Lam,D)>=t.., R(Lam,D)>=0 ; see EXTEND.md Theorem 3.  skew=True keeps the omega bound."""
    import cvxpy as cp
    n=len(Gs); r=dist(X); J=np.array([[0,1.],[-1,0]]); L={};cons=[]
    for a in range(n):
        for b in range(a+1,n):
            S=cp.Variable((2,2),symmetric=True); T0=T(Gs[a],Gs[b])/r[a,b]; k=(T0[0,1]-T0[1,0])/2
            L[a,b]=S+J*(k if skew else cp.Variable()); L[b,a]=L[a,b].T
    D=[cp.Variable((2,2),symmetric=True) for _ in range(n)]
    Z=cp.bmat([[D[a] if a==b else -2*L[a,b] for b in range(n)] for a in range(n)])
    R=[[None]*(n+1) for _ in range(n+1)]; R[0][0]=T(h,h)
    for a in range(n):
        t=T(h,Gs[a]); 
        m=(t+t.T)/2-D[a]/2+sum((L[a,b]+L[a,b].T)/2 for b in range(n) if b!=a)+J*cp.Variable(); R[0][a+1]=m;R[a+1][0]=m.T; R[a+1][a+1]=T(Gs[a],Gs[a])
        for b in range(a+1,n):
            g=T(Gs[a],Gs[b])-r[a,b]*L[a,b]+J*cp.Variable(); R[a+1][b+1]=g;R[b+1][a+1]=g.T
    R=cp.bmat(R); t=cp.Variable()
    p=cp.Problem(cp.Maximize(t),[Z>>0,R-np.diag([1,1]+[0]*(2*n))*t>>0,t<=1])   # infeasible if t<0 only
    try: p.solve(solver=cp.CLARABEL)
    except Exception: return -9
    return t.value if t.value is not None else -9
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); pbh=float(sys.argv[3]); Tm=float(sys.argv[4]); do=len(sys.argv)>5; t0=time.time(); C=Counter(); mr=0;ide=0
    while time.time()-t0<Tm:
        s=sample(rng,n,pbh)
        if s is None: continue
        Gs,h,X=s; p=points(X,rng,1500); H,ra=Hat(Gs,h,X,p); S=Sq(H); I4=np.linalg.det(S); sc=1+(1/ra).max(1)
        ok=(I4>0).all() and (S[:,0,0]>0).all(); w2=(omega(Gs,X,p)**2).sum(1)
        okw=ok and (I4>w2).all()
        crit=[np.linalg.eigvalsh(Mcal(Gs,h,X,f)).min()>-1e-10 for f in range(3)]
        key=("reg" if ok else "bad","caus" if okw else "-", "M:%d%d%d"%tuple(crit))
        if do: key+=("SDP" if sdp(Gs,h,X)>1e-7 else "no",)
        if any(crit):
            Sh=np.linalg.det(T(h,h)); mr=max(mr,((w2+Sh)/I4).max())
        C[key]+=1
    print("n",n,"pbh",pbh,"max (w2+I4h)/I4 when M>=0:",mr)
    for k,v in sorted(C.items(),key=lambda z:-z[1]): print("  ",k,v)
