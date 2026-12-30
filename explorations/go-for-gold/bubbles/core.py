"""Shared code.  A charge vector is a real tensor G[al,be,i] (2x2x2), H = sum over al,be,i of G x0^(1-al) x1^(1-be) x2^(1-i).
T(G,G')^{ij} = polarised BC-AD:  v_i v_j T(H,H)^{ij} = S(x2), v=(x2,1);  <G,G'> = 2(T^{12}-T^{21});  I4 = det T(H,H).
fac=0,1,2 picks which SL(2) factor is left open."""
import numpy as np
_t=np.zeros((4,4)); _t[1,2]=_t[2,1]=.5; _t[0,3]=_t[3,0]=-.5      # A=00 B=01 C=10 D=11 ; BC-AD
def T(G,H,fac=2):
    g=np.moveaxis(G,fac,-1).reshape(G.shape[:0]+(4,2)); h=np.moveaxis(H,fac,-1).reshape((4,2)); return g.T@_t@h
def symp(G,H): t=T(G,H); return 2*(t[0,1]-t[1,0])
def d6(q,P): return q*np.einsum('a,b,c',[1,-P[0]],[1,-P[1]],[1,-P[2]])
def dist(X): return np.linalg.norm(X[:,None]-X[None],axis=2)
def Mcal(Gs,h,X,fac=2):
    """2n x 2n matrix: diagonal blocks 2T(G_a,H_a), H_a=h+sum_{b!=a}G_b/r_ab ; off-diagonal -2T(G_a,G_b)/r_ab."""
    n=len(Gs); r=dist(X); M=np.zeros((2*n,2*n))
    for a in range(n):
        Ha=h+sum(Gs[b]/r[a,b] for b in range(n) if b!=a); M[2*a:2*a+2,2*a:2*a+2]=2*T(Gs[a],Ha,fac)
        for b in range(n):
            if b!=a: M[2*a:2*a+2,2*b:2*b+2]=-2*T(Gs[a],Gs[b],fac)/r[a,b]
    return M
def Hat(Gs,h,X,pts): ra=np.linalg.norm(pts[:,None]-X[None],axis=2); return h[None]+np.einsum('pa,aijk->pijk',1/ra,np.array(Gs)),ra
def Sq(H,fac=2):
    g=np.moveaxis(H,fac+1,-1).reshape(len(H),4,2); return np.einsum('pai,ab,pbj->pij',g,_t,g)
def omega(Gs,X,pts):
    r=dist(X); ra=np.linalg.norm(pts[:,None]-X[None],axis=2); w=np.zeros_like(pts)
    for a in range(len(Gs)):
        for b in range(a+1,len(Gs)):
            w+=symp(Gs[a],Gs[b])*np.cross(pts-X[a],pts-X[b])/(ra[:,a]*ra[:,b]*r[a,b]*(ra[:,a]+ra[:,b]+r[a,b]))[:,None]
    return w
def points(X,rng,N=2000,lo=-5,hi=3):
    n=len(X); s=max(np.abs(X-X.mean(0)).max(),1e-9); d=rng.normal(size=(N,3)); d/=np.linalg.norm(d,axis=1)[:,None]
    return X[rng.integers(n,size=N)]+d*(s*10**rng.uniform(lo,hi,N))[:,None]
