# brute numerical test of gauss(): Theta_g/(eta etabar^3) at gamma tau against sum over p in K_g*/4
from scan import *
x=sols[0]; g=Lift(Mi,x[:10]); V,Gk,Gi,v=sector(g); Gd=Gk.astype(float)
def eta_(t):
    r=cmath.exp(2j*pi*t/24)
    for n in range(1,200): r*=1-cmath.exp(2j*pi*t*n)
    return r
BV=Bf.dot(V).astype(float)     # ambient: n,w,l,r ; left dir for U: (n+w)/sqrt2, right (n-w)/sqrt2
# left unit vector: positive direction inside the Q8-invariant space
from inv import fixed_all
V0=fixed_all([Mi,Mj]); C0=Bf.dot(V0).astype(float); e_=np.array(eta.tolist(),dtype=float); G0=C0.T.dot(e_).dot(C0); wv,U0=np.linalg.eigh(G0); lv=C0.dot(U0[:,-1])/math.sqrt(wv[-1]); le=e_.dot(lv)
print('checks l^2',lv.dot(le),'l.x,y,z',[float(X[h].astype(float).dot(le)) for h in 'ijk'])
PL=lambda P:P.dot(le)**2; PR=lambda P:P.dot(le)**2-((P.dot(e_))*P).sum(1)
MAJ=2*np.outer(le,le)-e_+2*np.diag([0,0,1,1,1,1,0,0,0,0]); Tm=np.linalg.cholesky(MAJ+1e-12*np.eye(10)).T
def pts(shift,scale,R):       # points BV*(shift+scale*Z^4), norm<=R
    Q=BV.T.dot(MAJ).dot(BV)*scale**2; Lc=np.linalg.cholesky(np.linalg.inv(Q)); w=[int(math.ceil(math.sqrt(R)*np.linalg.norm(Lc[a]))) +1 for a in range(4)]
    gr=np.array(list(itertools.product(*[range(-a,a+1) for a in w])),dtype=float)
    P=(shift+scale*gr); A_=P.dot(BV.T); k=(PL(A_)+PR(A_))<=R; return P[k],A_[k]
def th(t,P,A_,ph): return np.sum(ph*np.exp(1j*pi*t*PL(A_)-1j*pi*np.conj(t)*PR(A_)))
t=0.07+0.5j; gt=t/(2*t+1); print('Im gt',gt.imag)
P,A_=pts(np.zeros(4),1,8/gt.imag); lhs=th(gt,P,A_,np.exp(2j*pi*P.dot(Gd).dot(v.astype(float))))/(eta_(gt)*eta_(gt).conjugate()**3)
# rhs over (K_g*)/4 in cosets : coefs from gauss for each class
S=set(); f=[tuple([F(0)]*4)]; S.add(f[0]); gens=[Gi[:,a]/4 for a in range(4)]
tot=0; cnt=0
P,A_=pts(np.zeros(4),1,1); 
Gi4=Gi.astype(float)/4; BD=BV.dot(Gi4)
Q=BD.T.dot(MAJ).dot(BD); Lc=np.linalg.cholesky(np.linalg.inv(Q)); R=8/t.imag; w=[int(math.sqrt(R)*np.linalg.norm(Lc[a]))+1 for a in range(4)]
print('box',w)
import collections
rest=np.array(list(itertools.product(*[range(-c,c+1) for c in w[1:]])),dtype=np.int16); keep=[]
for a0 in range(-w[0],w[0]+1):
    M_=np.hstack([np.full((len(rest),1),a0,dtype=np.int16),rest]).astype(np.float32); X_=M_.dot((Tm.dot(BD)).T.astype(np.float32)); k=(X_**2).sum(1)<=R; keep.append(M_[k].astype(int))
arrs=np.vstack(keep); A_=arrs.dot(BD.T); print(len(arrs))
# gauss sum vectorised: C(p)= sum_s exp(-2pi i s^2 +2 pi i p.s)
N=4; S={tuple([F(0)]*4)}; fr_=list(S)
while fr_:
    nf=[]
    for s in fr_:
        for a in range(4):
            u=tuple((q+y)%N for q,y in zip(s,Gi[:,a]))
            if u not in S: S.add(u); nf.append(u)
    fr_=nf
sarr=np.array([[float(q) for q in s] for s in S])+v.astype(float); q=np.einsum('ab,bc,ac->a',sarr,Gd,sarr); W=np.exp(-2j*pi*q)
u,invx=np.unique(arrs%8,axis=0,return_inverse=True); cu=np.zeros(len(u),complex)
for b in range(0,len(u),1000): cu[b:b+1000]=np.exp(2j*pi*(u[b:b+1000]/4).dot(sarr.T)).dot(W)
C=cu[invx.ravel()]
C*=cmath.exp(2j*pi*(2/24)*(1-3))/(float(det(Gk))*N**4)
rhs=np.sum(C*np.exp(1j*pi*t*PL(A_)-1j*pi*np.conj(t)*PR(A_)))/(eta_(t)*eta_(t).conjugate()**3)
print(lhs,rhs,lhs/rhs)
