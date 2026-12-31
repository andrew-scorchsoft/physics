import numpy as np
from loc import *
import sys
OFF='off' in sys.argv
def fpow(M,p):
    w,v=np.linalg.eigh(M);return (v*w**p)@v.T
def test(k,pos,groups,rng):
    # pos: list of complex 2-vectors ; groups: (A,B) sets defining translation direction
    B1=np.diag([p[0] for p in pos]).astype(complex);B2=np.diag([p[1] for p in pos]).astype(complex)
    n=lambda:(rng.normal(size=(k,k))+1j*rng.normal(size=(k,k)))*.0
    # ordered commuting start with off-diagonals zero, I=sqrt(2 zeta)
    z=pack(B1+n(),B2+n(),np.ones(k)*2**.5+0j,np.zeros(k,complex)+0j)
    # give coincident points an EH-type nilpotent
    # noise inside the clusters only: off-block noise tilts the frame by O(1/s), and T is then
    # no longer the translation of B5 (the first column then falls more slowly than s^-2)
    lab=np.array([0 if i in groups[0] else (1 if i in groups[1] else 2) for i in range(k)])
    nb=lambda:.1*(rng.normal(size=(k,k))+1j*rng.normal(size=(k,k)))*((lab[:,None]==lab[None,:])|OFF)
    nv=lambda:.1*(rng.normal(size=k)+1j*rng.normal(size=k))
    z=z+pack(nb(),nb(),nv(),nv())
    z,r=solve(z,k,1.0)
    H=herm(k);LH=[act(h,z,k)*1j for h in H]
    G=[structs(v,k) for v in LH]
    L=np.array([[ip(a,b) for a in LH] for b in LH])
    A,B=groups;d=np.zeros((k,k),complex)
    for i in A:d[i,i]=1/len(A)
    for i in B:d[i,i]=-1/len(B)
    d/=np.linalg.norm(d)
    T=pack(d,0*d,np.zeros(k),np.zeros(k))
    Lm=np.linalg.inv(L)
    e=T.copy()
    for c in range(4):
        co=Lm@np.array([ip(G[a][c],T) for a in range(k*k)])
        e=e-sum(co[a]*G[a][c] for a in range(k*k))
    def Cb(x):  # matrix (4, h, 2n) y -> C(x,y)
        out=[]
        for h in H:
            g=1j*act(h,x,k)
            for s in structs(g,k): out.append(np.concatenate([s.real,s.imag]))
        return np.array(out).reshape(k*k,4,-1)
    C=Cb(e)
    # tangent projector
    Tn=np.array([np.concatenate([g.real,g.imag]) for a in range(k*k) for g in G[a]])
    Q,_=np.linalg.qr(Tn.T);Pt=np.eye(Q.shape[0])-Q@Q.T
    X=np.einsum('ab,bcy->acy',fpow(L,-.5),C)@Pt
    n1=np.linalg.norm(X.reshape(-1,X.shape[-1]),2)
    # zero-heavy (theta0,lambda) via v=I_c l L^{-1} N ; lambda=L^{-1/4}
    n2=0
    Lq=fpow(L,-.25)
    for c in range(1,4):
        V=np.array([np.concatenate([G[a][c].real,G[a][c].imag]) for a in range(k*k)]).T@Lm
        Y=np.einsum('ab,bcy,yn->acn',Lq,C,V);n2=max(n2,np.linalg.norm(Y.reshape(-1,Y.shape[-1]),2))
    # weaker input: unit quadratic-form only
    # (theta0, heavy theta) via chi=L^{-1/2}Xi, heavy=l L^{-3/4}
    n3=0
    for c in range(4):
        V=np.array([np.concatenate([G[a][c].real,G[a][c].imag]) for a in range(k*k)]).T@fpow(L,-.75)
        Y=np.einsum('ab,bcy,yn->acn',fpow(L,-.5),C,V);n3=max(n3,np.linalg.norm(Y.reshape(-1,Y.shape[-1]),2))
    return r,np.linalg.norm(e-T),n1,n2,n3,np.linalg.eigvalsh(L)[0]
rng=np.random.default_rng(1)
for name,k,mk,gr in [('pair+1: V_root',3,lambda s:[(0,0),(1.0,.5),(s,.3*s)],([0,1],[2])),
                 ('pair at s, third at 30s: V_inner',3,lambda s:[(0,0),(s,.2*s),(30*s,9*s)],([0],[1])),
                 ('2+2 : root',4,lambda s:[(0,0),(1.0,.5),(s,.3*s),(s+.8,.3*s-.7)],([0,1],[2,3]))]:
    print(name);prev=None
    for s in (10,20,40,80,160):
        rr=np.array(test(k,mk(s),gr,rng));
        print(s,rr, '' if prev is None else 'slopes '+str(np.round(np.log2(prev[1:5]/rr[1:5]),2)));prev=rr
