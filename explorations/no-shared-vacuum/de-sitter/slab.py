"""Sorkin-Johnston state on a sprinkled slab |t|<T of global de Sitter space (radius 1, conformal time t).

Set-up of Surya, X and Yazdi, arXiv 1812.10228: retarded matrix K = C/2 (D=2) or
sqrt(rho)/(2 pi sqrt 6) L (D=4), which is the conformally coupled massless field (m_c^2 = 0 or 2);
other masses K_m = K (1 + (m^2 - m_c^2) K/rho)^-1 (their eqs. masslessgreen, retgreendS).
Re W_SJ = |Delta|/2.   Usage: slab.py D T rho mass seed
Appends one line of JSON to runs.jsonl."""
import os,sys,json,time
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import numpy as np
from scipy.linalg import eigh,solve_triangular
from math import pi
HERE=os.path.dirname(os.path.abspath(__file__))
def volume(D,T): return 4*pi*np.tan(T) if D==2 else 4/3*pi**2*np.tan(T)*(np.cos(2*T)+2)/np.cos(T)**2
def sprinkle(D,T,rho,rng,extra=None):
    n=rng.poisson(rho*volume(D,T)); X=np.tan(T)
    if D==2: s=rng.uniform(-X,X,n)                     # s = tan t = sinh(proper time)
    else:                                              # density (1+s^2) ds
        s=np.empty(0)
        while len(s)<n:
            q=rng.uniform(-X,X,4*n+100); s=np.append(s,q[rng.random(len(q))<(1+q*q)/(1+X*X)])
        s=s[:n]
    s=np.sort(s); w=rng.normal(size=(n,D)); w/=np.linalg.norm(w,axis=1)[:,None]
    return np.column_stack([s,np.sqrt(1+s*s)[:,None]*w])      # ambient coordinates, sorted in time
def zmat(X): return X[:,1:]@X[:,1:].T-np.outer(X[:,0],X[:,0])
def retarded(D,X,rho,m,Z=None):
    """K[i,j] non-zero for j after i"""
    Z=zmat(X) if Z is None else Z
    C=np.triu(Z>1,1).astype(np.float32); C2=C@C
    if D==2: K=.5*C.astype(float); d=m*m
    else: K=(np.sqrt(rho)/(2*pi*np.sqrt(6))*(C*(C2<.5))).astype(float); d=m*m-2
    L=(C*(C2<.5)).astype(bool); del C,C2
    if abs(d)>1e-9:
        n=len(K); K=solve_triangular(np.eye(n)+d/rho*K,K,unit_diagonal=True,check_finite=False)
    return K,L
def absval(A):
    """|A| for real antisymmetric A"""
    S=A.T@A; w,V=eigh(S,overwrite_a=True,check_finite=False,driver="evd")
    np.maximum(w,0,out=w); s=np.sqrt(w); return (V*s)@V.T,s
def run(D,T,rho,m,seed):
    t0=time.time(); X=sprinkle(D,T,rho,np.random.default_rng(seed)); Z=zmat(X); K,L=retarded(D,X,rho,m,Z)
    n=len(X); A=K-K.T; row2=(A*A).sum(1); lt=L.sum(1)+L.sum(0)
    W,s=absval(A); W*=.5; dg=np.diag(W).copy(); t=np.arctan(X[:,0]); mid=np.abs(t)<.4
    # retarded-towards-the-throat state: a + sum over y nearer the throat Delta^2/4a
    a=np.abs(X[:,0]); near=((A*A)*(a[None,:]<a[:,None])).sum(1)
    out=dict(D=D,T=T,rho=rho,m=m,seed=seed,N=n,mean=dg.mean(),median=float(np.median(dg)),mid=float(dg[mid].mean()),nmid=int(mid.sum()),
      midsd=float(dg[mid].std()),p5=float(np.quantile(dg,.05)),max=float(dg.max()),maxDelta=float(np.abs(A).max()),
      row2mid=float(row2[mid].mean()),linksmid=float(lt[mid].mean()),throatbound=float(np.sqrt(near.mean())),nearmax=float(near.max()))
    tb=np.linspace(-1.6,1.6,33); c=np.histogram(t,tb)[0]; out["tprof"]=[None if k==0 else float(v/k) for v,k in zip(np.histogram(t,tb,weights=dg)[0],c)]; out["tcount"]=c.tolist()
    # pair averages against geodesic distance, all pairs with Z>-1, and pairs with both points in |t|<0.8
    iu=np.triu_indices(n,1)
    for name,sel in (("all",None),("inner",np.abs(t)<.8)):
        if sel is None: z=Z[iu]; w=W[iu]
        else:
            ii=np.flatnonzero(sel); q=np.ix_(ii,ii); u=np.triu_indices(len(ii),1); z=Z[q][u]; w=W[q][u]
        for kind,ok,dist in (("causal",z>1,np.arccosh),("space",(z<1)&(z>-1),np.arccos)):
            d=dist(z[ok]); b=np.arange(0,8.01,.1); c=np.histogram(d,b)[0]; h=np.histogram(d,b,weights=w[ok])[0]; h2=np.histogram(d,b,weights=w[ok]**2)[0]
            k=c.nonzero()[0].max()+1 if c.any() else 0
            out[f"{name}_{kind}"]=dict(n=c[:k].tolist(),mean=[float(x/max(y,1)) for x,y in zip(h[:k],c[:k])],sq=[float(x/max(y,1)) for x,y in zip(h2[:k],c[:k])])
    out["secs"]=round(time.time()-t0,1)
    return out
if __name__=="__main__":
    D=int(sys.argv[1]); T,rho,m=map(float,sys.argv[2:5]); seed=int(sys.argv[5])
    o=run(D,T,rho,m,seed); open(os.path.join(HERE,"runs.jsonl"),"a").write(json.dumps(o)+"\n")
    print(*(f"{k}={o[k]:.4g}" for k in ("D","T","rho","m","seed","N","mean","median","mid","nmid","p5","maxDelta","row2mid","linksmid","throatbound","secs")),flush=True)
