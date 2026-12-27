# 4D point response with count weights, read at inserted receivers on the axis every 0.5 smearing lengths.
# Matrix method: interval counts are C@C, then forward substitution. use: simulate.py eps T runs seed OUT.npz
import numpy as np,sys,time
from math import comb,pi
A={'K5':[1,-11.162625,34.121125,-54.2645,47.01,-16.704],'K7':[1,-9.4855703125,23.463140625,-27.0155703125,13.553,-7.028,15.844,-10.331]}
def bs(a):
    H=[sum(1/i for i in range(1,k+1)) for k in range(len(a))]; return np.array(a)/(3*sum(x*h for x,h in zip(a,H)))
eps=float(sys.argv[1]);T=float(sys.argv[2]);N=int(sys.argv[3]);seed=int(sys.argv[4]);out=sys.argv[5]
rng=np.random.default_rng(seed);rho=1/eps
nmax=int(60/eps)+50
n=np.arange(nmax+1.)
Ut={}
for k,a in A.items():
    b=bs(a);u=np.zeros(nmax+1)
    for j,bj in enumerate(b):
        c=np.ones(nmax+1)
        for i in range(j): c*=(n-i)/(i+1)
        c[:j]=0
        u+=bj*c*eps**j*(1-eps)**np.maximum(n-j,0)
    Ut[k]=eps*u
rec=np.arange(1,T+1e-9,.5)
res={k:[] for k in A}
t0=time.time()
for s in range(N):
    M=rng.poisson(rho*pi/24*T**4)
    # uniform in diamond: double cone
    P=np.empty((0,4))
    while len(P)<M:
        q=np.c_[rng.uniform(0,T,2*M),rng.uniform(-T/2,T/2,(2*M,3))]
        rr=np.sqrt((q[:,1:]**2).sum(1)); q=q[rr<np.minimum(q[:,0],T-q[:,0])]; P=np.r_[P,q]
    P=P[:M];P=P[np.argsort(P[:,0])].astype(np.float32)
    X=np.r_[np.zeros((1,4),np.float32),P]
    Rr=np.c_[rec,np.zeros((len(rec),3))].astype(np.float32)
    def rel(a,b):
        dt=b[None,:,0]-a[:,None,0]; d2=((a[:,None,1:]-b[None,:,1:])**2).sum(-1) if len(a)*len(b)<2e6 else (a[:,1:]**2).sum(1)[:,None]+(b[:,1:]**2).sum(1)[None]-2*a[:,1:]@b[:,1:].T
        return ((dt>0)&(dt*dt>d2)).astype(np.float32)
    C=rel(X,X); C[0]=1;C[0,0]=0
    CR=rel(X,Rr); CR[0]=1
    cnt=C@C; cR=C@CR     # number strictly between
    n_=np.minimum(np.rint(cnt),nmax).astype(np.int32); nR=np.minimum(np.rint(cR),nmax).astype(np.int32)
    del cnt
    for k in A:
        W=(Ut[k].astype(np.float32)[n_]*C)
        m=len(X);phi=np.zeros(m);phi[0]=1
        B=256
        W=W.T
        for i0 in range(0,m,B):   # forward substitution in blocks
            i1=min(m,i0+B)
            v=W[i0:i1,:i0]@phi[:i0] if i0 else np.zeros(i1-i0)
            if i0==0: v[0]=1
            for i in range(i0,i1):
                phi[i]=v[i-i0]+W[i,i0:i]@phi[i0:i]
        res[k].append((Ut[k][nR]*CR).T@phi)
    if s in(0,): print('one sprinkling',M,time.time()-t0,flush=True)
np.savez(out,rec=rec,**{k:np.array(v) for k,v in res.items()})
