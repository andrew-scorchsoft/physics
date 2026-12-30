"""5D infinity with one or two rank-one centres e=(0,1) (null or (w,w)>0), fluxed D6s and sometimes a centre with a horizon.
Theorem 3 needs: M>=0 forces S11>0 at each e=(0,1) centre, M positive off the trivial directions, and I4>w^2. Also tests I4-w^2 >= l0 l1 S11."""
import sys,time; import numpy as np
from ref_common import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 11); ip=lambda u,v:u@F@v
def perp(ys,null):
    """random w orthogonal to ys, null or with (w,w)>0"""
    B=np.linalg.svd(np.array(ys)@F)[2][len(ys):]; ev,U=np.linalg.eigh(B@F@B.T); c=U.T@rng.normal(size=len(ev)); q=ev*c*c
    if ev.max()<=1e-6: return None
    if null:
        if ev.min()>=0: return None
        c[ev<0]*=np.sqrt(q[ev>0].sum()/-q[ev<0].sum())
    elif q.sum()<=0: c[ev<0]*=.9*np.sqrt(q[ev>0].sum()/-q[ev<0].sum())
    return (U@c)@B
def sample():
    nd=rng.integers(1,4); ns=rng.integers(1,3); hor=rng.random()<.3; q=rng.choice([-1,1,2],nd).astype(float); q[-1]=1-q[:-1].sum()
    if q[-1]==0: return
    l=np.exp(rng.normal(size=3)); n=nd+hor+ns; X=rng.normal(size=(n,3)); P=2*rng.normal(size=(nd,2)); h1=np.array([0,0,0,-l[2]])
    A=[q[a]*np.array([1,-P[a,1],-P[a,0],P[a,0]*P[a,1]]) for a in range(nd)]
    if hor:                                                       # D6-neutral, (g1,g1)>0, like a black ring
        g=rng.normal(size=4); g[0]=0; g[2]=abs(g[2])*np.sign(g[1]); A.append(g)
    A+=[np.zeros(4)]*ns; D=np.linalg.norm(X[:,None]-X[None],axis=2)+np.eye(n); y=[h1+sum(A[b]/D[a,b] for b in range(n) if b!=a) for a in range(n)]
    W={}
    for a in range(nd+hor,n):
        w=perp([y[a]],rng.random()<.5)
        if w is None: return
        W[a]=w*np.exp(rng.normal())*rng.choice([-1,1])
    # unknowns: s_b (D6 second columns), one constant c; for the horizon centre a random second column, plus t*g1
    g2=rng.normal(size=4)*.3 if hor else None; base=np.zeros((n,4)); 
    if hor: base[nd]=g2
    for a in W: base[a]=W[a]
    h2=np.array([0,-l[0],-l[1],0]); N=nd+hor; M=np.zeros((N,N+1)); rhs=np.zeros(N)
    for a in range(N):
        rhs[a]=-(ip(A[a],h2)+sum(ip(A[a],base[b])/D[a,b] for b in range(n) if b!=a)-ip(base[a],y[a])); M[a,N]=ip(A[a],[0,0,0,1.])
        for b in range(N): M[a,b]=-ip(A[a],y[a]) if a==b else ip(A[a],A[b])/D[a,b]
    s=np.linalg.lstsq(M,rhs,rcond=None)[0]; G=[np.stack([A[a],base[a]+(s[a]*A[a] if a<N else 0)],1) for a in range(n)]
    if hor and np.linalg.eigvalsh(T(G[nd],G[nd]))[0]<=0: return
    return G,np.stack([h1,h2+[0,0,0,s[N]]],1),X,l,[ip(y[a],y[a]) for a in W]
c={}; t0=time.time(); skip=0; smallest=np.inf; bound=np.inf
while time.time()-t0<50:
    s=sample()
    if s is None: continue
    G,h,X,l,yy=s; M,err=Mat(G,h,X)
    if err>1e-8: skip+=1; continue
    e=least(G,M); p=probe(X,rng,4000); ok,S,I,w2=causal(G,h,X,p)
    if e<=0 and ok: ok=causal(G,h,X,probe(X,rng,200000,-8,7))[0]
    if abs(e)<1e-9: skip+=1; continue
    if e>0:
        smallest=min(smallest,min(yy)); q=(np.abs(S[:,0,0]*S[:,1,1])*1e-9<I)&(np.linalg.norm(p[:,None]-X[None],axis=2).min(1)>1e-2)&(np.abs(p).max(1)<1e2); bound=min(bound,((I-w2)/(l[0]*l[1]*S[:,0,0]))[q].min())
    k=(bool(e>0),ok,bool(min(yy)>0)); c[k]=c.get(k,0)+1
print("(M>0 off K0, causal where sampled, S11>0 at every e=(0,1) centre): count"); [print("  ",k,v) for k,v in sorted(c.items(),reverse=True)]
print("skipped",skip,"; when M>0: least S11 at such a centre %.3g, least (I4-w^2)/(l0 l1 S11) more than 0.01 from the centres %.9f"%(smallest,bound))
