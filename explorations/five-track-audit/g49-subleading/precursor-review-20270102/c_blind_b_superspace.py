"""Chiral on-shell superspace: int d^8eta  delta^8(Q)|_{H1,H2} * (v_AB q^A1 q^B1)(v_CD q^C2 q^D2)."""
import numpy as np
def mat(p): # antisym p^{AB}, Pf = -p^2
    p=np.asarray(p,complex); P=np.zeros((4,4),complex)
    P[0,1]=p[0]+p[1];P[2,3]=p[0]-p[1];P[0,2]=p[2]+1j*p[3];P[1,3]=p[2]-1j*p[3];P[0,3]=p[4]+1j*p[5];P[1,2]=-(p[4]-1j*p[5])
    return P-P.T
eps=np.array([[0,1],[-1,0]])
import itertools
E4=np.zeros((4,)*4)
for q in itertools.permutations(range(4)): E4[q]=np.linalg.det(np.eye(4)[list(q)])
low=lambda P: np.einsum('abcd,cd->ab',E4,P)/2
def lam(P): # P = lam eps lam^T (rank 2)
    i,j=np.unravel_index(np.argmax(abs(P)),P.shape); x=P[:,i];y=P[:,j]   # P = (x y^T - y x^T)/P_ij * s
    L=np.stack([x,y],1); R=L@eps@L.T; s=P[i,j]/R[i,j]; L=L*np.sqrt(s+0j); assert abs(L@eps@L.T-P).max()<1e-10; return L
e=np.eye(6);u=e[2]+1j*e[3];v=e[2]-1j*e[3];p1=e[0]+e[1];p2=e[0]-e[1]
U,V=mat(u),mat(v)
def meet(P,Q): # common vector of two 2-planes
    A=np.hstack([lam(P),-lam(Q)]); n=np.linalg.svd(A)[2][-1].conj(); assert np.linalg.svd(A)[1][-1]<1e-9; return lam(P)@n[:2]
c1,c2=meet(mat(p1),U),meet(mat(p2),U)
r=np.outer(c1,c2)-np.outer(c2,c1); k=r[np.nonzero(abs(U)>.5)]/U[np.nonzero(abs(U)>.5)]
print('chi1^chi2 = k * u^{AB}: k',k.round(6),'resid',abs(r-k[0]*U).max())
c1=c1/k[0]
uA=np.einsum('abcd,c,d->ab',E4,c1,c2)   # coefficient of eta1 eta2 in delta^4(Q_I):  q^A q^B uA/2 (up to common sign)
vA=low(V)
rng=np.random.default_rng(3)
def run(l,lp):
    M=np.hstack([lam(mat(l)),lam(mat(lp))])
    a=M.T@uA@M; b=M.T@vA@M
    a0=a[0,1]*b[2,3]; a2=a[2,3]*b[0,1]
    A,B=a[:2,2:],b[:2,2:]                       # eta_l^a eta_l'^b
    # eta1eta3*eta2eta4 = - eta1eta2eta3eta4  => pairing  -(a13 b24 + a24 b13) + a14 b23 + a23 b14
    a1=-(A[0,0]*B[1,1]+A[1,1]*B[0,0])+A[0,1]*B[1,0]+A[1,0]*B[0,1]
    Bd=-eps@B@eps.T                             # so that a1 = sum A*Bd
    assert abs((A*Bd).sum()-a1)<1e-10
    P=lambda s:(np.einsum('ac,bd->abcd',np.eye(2),np.eye(2))+s*np.einsum('ad,bc->abcd',np.eye(2),np.eye(2)))/2
    out={}
    for s in(1,-1):
        for sp in(1,-1):
            out[s,sp]=np.einsum('ab,cd,acef,bdgh,eg,fh->',A,A,P(s),P(sp),Bd,Bd)
    S=np.array([a0*a0,a2*a2,2*a0*a2,out[-1,-1]]); F=2*(a0+a2)*a1; T=out[1,1]
    assert abs(out[1,-1])+abs(out[-1,1])<1e-9
    return S,F,T,np.linalg.det(M)
nrm=None
for _ in range(5):
    n=rng.normal(size=5);n/=np.linalg.norm(n);l=np.r_[1,n];lp=np.r_[1,-n];t=n[1]**2+n[2]**2
    S,F,T,d=run(l,lp); tot=S.sum()+F+T
    if nrm is None: nrm=(S[0]/t**2); print('common normalisation (from ONE scalar) ',nrm)
    print('t=%.4f'%t,'5 scalars/t^2',(S/nrm/t**2).real.round(8),'imag',abs((S/nrm).imag).max().round(12),'F',(F/nrm).round(8),8*t*(2-t),'T',(T/nrm).round(8),16-16*t+3*t*t,'tot',(tot/nrm).round(8))
