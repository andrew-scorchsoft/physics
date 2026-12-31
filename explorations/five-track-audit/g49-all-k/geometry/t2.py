"""Pointwise check: fermion zero-mode fibre integral = 4^{n'} * Pf(Omega)  (n'=k-1), k=2,3,
and L^{-1/2}C(e_a,e_b) decay."""
import numpy as np,sys
from geom import *
from itertools import permutations
def pf_density(R):
    n=len(R);from itertools import combinations
    pairs=list(combinations(range(n),2));F={}
    for a,b in pairs: F[a,b]=[((1<<c)|(1<<d),c,d,R[a,b,c,d]) for c,d in pairs]
    def sg(m1,c,d):   # sign to append e^c e^d to monomial m1 (sorted)
        x=bin(m1>>(c+1)).count('1')+bin(m1>>(d+1)).count('1');return -1 if x&1 else 1
    tot=0.
    for m in matchings(list(range(n))):
        p=[x for q in m for x in q];s=round(np.linalg.det(np.eye(n)[p]))
        poly={0:1.}
        for a,b in m:
            new={}
            for m1,v in poly.items():
                for m2,c,d,r in F[a,b]:
                    if m1&m2 or r==0: continue
                    new[m1|m2]=new.get(m1|m2,0)+v*r*sg(m1,c,d)
            poly=new
        tot+=s*poly.get((1<<n)-1,0.)
    return tot
def fibre(s,y):
    R,L,H,b,Li=s.curv(y);k=s.k;n=len(H);T=s.T
    N=s.dim
    # complex structure I_1 on V: multiply (B1,B2,I,J) by i
    def Jc(v):
        B1,B2,I,J=s.unpack(v);return s.pack(1j*B1,1j*B2,1j*I,1j*J)
    M=np.array([H@Jc(h) for h in H])      # on horizontals
    w,U=np.linalg.eig(M.T)
    # pick orthonormal real pairs e, Je -> unit holomorphic vectors are e regarded as complex (B1,B2,I,J) data
    basis=[];span=np.zeros((0,n))
    for i in range(n):
        v=np.eye(n)[i]
        for q in span: v=v-(v@q)*q
        if np.linalg.norm(v)<1e-6: continue
        v/=np.linalg.norm(v);Jv=M.T@v if False else v@M
        basis.append(v@H);span=np.vstack([span,v,Jv])
        if len(basis)==n//2: break
    E=[s.unpack(v) for v in basis]
    K=np.zeros((n//2,n//2,k*k),complex)
    for i,e in enumerate(E):
        for j,f in enumerate(E):
            c=lambda a,b:a@b-b@a
            m=c(e[0],f[1])+c(f[0],e[1])+np.outer(e[2],f[3])+np.outer(f[2],e[3])
            K[i,j]=np.einsum('aij,ji->a',T,m)
    q=np.einsum('ija,ab,klb->ijkl',K,Li,K);S=q+q.transpose(0,2,1,3)+q.transpose(0,2,3,1)
    d=n//2;pr=[(p,round(np.linalg.det(np.eye(d)[list(p)]))) for p in permutations(range(d))]
    tot=0
    for a,sa in pr:
        for b_,sb in pr:
            for c_,sc in pr:
                t=sa*sb*sc
                for m in range(d): t=t*4*S[m,a[m],b_[m],c_[m]]
                tot+=t
    om=np.array([[np.trace(e[0]@f[1])-np.trace(f[0]@e[1])+e[2]@f[3]-f[2]@e[3] for f in E] for e in E])
    def pf(A):
        n=len(A);r=0
        for m in matchings(list(range(n))):
            p=[x for q in m for x in q];v=round(np.linalg.det(np.eye(n)[p]))
            for a,b in m: v=v*A[a,b]
            r+=v
        return r
    P=pf(om);assert abs(abs(P)-1)<1e-9
    return tot/P**4,R,L,S
if __name__=='__main__':
    s=Sp(2)
    from scipy.integrate import quad
    for r in (1e-3,0.7,2.):
        y=point(s,[(r/2,.3j*r),(-r/2,-.3j*r)]);f,R,L,S=fibre(s,y);print('k=2',r,'fibre',f,'4Pf',4*pf_density(R),'ratio',f/(4*pf_density(R)))
    s=Sp(3);rng=np.random.default_rng(1)
    for t in range(3):
        p=rng.normal(size=(3,2))+1j*rng.normal(size=(3,2));y=point(s,p*.8)
        f,R,L,S=fibre(s,y);P=pf_density(R);print('k=3 fibre',f,'16Pf',16*P,'ratio',f/(16*P),'Ric',abs(np.einsum('ijjl->il',R)).max())
