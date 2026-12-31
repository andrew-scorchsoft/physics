"""(1) 4-boson disk <a a w wbar>, pictures (0,0,-1,-1): numerical integral vs closed form and low-energy limit.
(2) fermion-square cross checks (spacetime-SUSY-type; NOT used in the derivation)."""
import mpmath as mp, numpy as np
from fact import *
# (1)  integrand: x^{S-2}(1-x)^T {(1-S)(r+1/r)/2 -/+ S (r-1/r)/2}, r=(1-x)^(-1/2); a^+(0) a^-(x) w(1) wbar(inf)
def amp(S,T,sg):
    f=lambda x: x**(S-2)*(1-x)**T*((1-S)*((1-x)**-.5+(1-x)**.5)/2 - sg*S*((1-x)**-.5-(1-x)**.5)/2)
    return mp.quad(f,[0,.25,.5,.75,1])
cl=lambda S,T,sg: -.5*mp.gamma(S)*mp.gamma(T+.5)/mp.gamma(S+T+.5)*(S+2*T+sg*S)
for Sx,Tx in((2.3,1.7),(3.1,.9)):
    for sg in(1,-1): print("num/closed",Sx,Tx,sg,amp(Sx,Tx,sg)/cl(Sx,Tx,sg))
S_,T_=mp.mpf('1e-6'),mp.mpf('2.7e-6')
print('IR: A*2+[(S+2T)/S] ->', [2*cl(S_,T_,s)+(S_+2*T_)/S_ for s in(1,-1)],' = -(2 x charge of w-operator)')
# (2a) D-term from fermion square: triplet part of M^dagger M on lambda^{adot}
rng=np.random.default_rng(1); k=3
cr=lambda *s: rng.normal(size=s)+1j*rng.normal(size=s)
def herm(): z=cr(k,k); return z+z.conj().T
w=cr(2,k); a=[herm() for _ in range(4)]
# signature: lambda^{adot} up basis
L=eps_dn_ud
for name,R in(('consistent',np.linalg.inv(L)),('flipped',-np.linalg.inv(L))):
    wb_up=w.conj(); wb_dn=R@wb_up; w_up=L@w
    A=sum(np.einsum('ab,ij->abij',sig[m],a[m]) for m in range(4))
    MM=np.zeros((2,2,k*k,k*k),complex); I=np.eye(k)
    col=lambda M:np.kron(M,I)   # left mult on row-major vec
    row=lambda M:np.kron(I,M.T) # right mult
    for x in range(2):
        for y in range(2):
            rx=np.kron(I,w[x][None,:]); ry=np.kron(I,w[y][None,:])          # (lambda w)_j
            lx=np.kron(wb_dn[x][None,:],I); ly=np.kron(wb_dn[y][None,:],I)  # (wbar lambda)
            MM[x,y]=rx.conj().T@ry+lx.conj().T@ly
            for al in range(2):
                X=col(A[al,x])-row(A[al,x]);Y=col(A[al,y])-row(A[al,y]); MM[x,y]+=X.conj().T@Y
    comm=lambda p,q:p@q-q@p
    def ad(M): return col(M)-row(M)
    def eb(c): # sigbar^{mn}=i etabar^c tau^c
        s=np.zeros((k,k),complex)
        for m in range(4):
            for n in range(4):
                sb=.5*(sigb[m]@sig[n]-sigb[n]@sig[m]); e=np.trace(sb@tau[c])/2/1j
                s+=1j*e*comm(a[m],a[n])
        return s
    for kap in(1,-1):
        err=0
        for c in range(3):
            trip=sum(tau[c][y,x]*MM[x,y] for x in range(2) for y in range(2))/2
            W=np.einsum('xj,xy,yi->ij',wb_dn,tau[c],w_up)
            fits=[np.linalg.norm(trip-f*ad(W*kap+eb(c)))/np.linalg.norm(trip) for f in(.5,1,-.5,-1)]
            err=max(err,min(fits))
        print('MM^dag triplet: wbar_dn raising',name,'kappa=%+d'%kap,'mismatch %.3f'%err)
# (2b) full fermion mass matrix: lambda-mu block of K K^dagger must vanish when chi.w=0
def Kmat(c,rd,chi,w,a,C=1.):
    n=2*4*k; N=2*n+2*4*k; K=np.zeros((N,N),complex)
    il=lambda x,A,i,j:x*4*k*k+A*k*k+i*k+j
    n=8*k*k; it_=lambda x,A,i,j:n+il(x,A,i,j); im=lambda A,i:2*n+A*k+i; iM=lambda A,i:2*n+4*k+A*k+i
    N=2*n+8*k; K=np.zeros((N,N),complex)
    def add(p,q,v): K[p,q]+=v;K[q,p]-=v
    wb_dn=rd['R']@w.conj(); r=range
    for p1 in it.product(r(2),r(4),r(2),r(4)):
        x,A,y,B=p1
        for i in r(k):
            for j in r(k):
                for l in r(k):
                    # coefficient Tr(f g chi)= f_ij g_jl chi_li
                    v=(rd['E'][x,y]*sum(chi[z][l,i]*Sb[z][A,B] for z in r(6)))*(-2*c['ll'])*rd['col']
                    if v: add(il(x,A,i,j),il(y,B,j,l),v/1)
                    v=(rd['F'][x,y]*sum(chi[z][l,i]*S[z][A,B] for z in r(6)))*(-2*c['tt'])*rd['col']
                    if v: add(it_(x,A,i,j),it_(y,B,j,l),v)
                    if A==B:
                        m=sum((rd['K'].T@sig[z]@rd['L'])[x,y]*a[z][l,i] for z in r(4))
                        # Tr[theta,a]lambda = theta a lambda - a theta lambda
                        add(it_(x,A,i,j),il(y,B,j,l),-c['a']*m)
                        m2=lambda i_,j_:sum((rd['K'].T@sig[z]@rd['L'])[x,y]*a[z][i_,j_] for z in r(4))
                        add(it_(x,A,i,j),il(y,B,l,i),c['a']*m2(j,l))
    for A in r(4):
        for i in r(k):
            for j in r(k):
                for y in r(2):
                    # c1 mubar^j w_i lam^{adot}_j^i ; c2 wbar^j mu_i lam_j^i
                    for x in r(2):
                        add(iM(A,j),il(y,A,j,i),c['1']*w[x][i]*rd['L'][x,y])
                        add(im(A,i),il(y,A,j,i),c['2']*wb_dn[x][j]*rd['L'][x,y])
                for B in r(4):
                    add(iM(A,i),im(B,j),c['m']*sum(S[z][A,B]*chi[z][i,j] for z in r(6)))
    return K,n
k=3;C1=1.
print('check: KK^dag blocks with chi w=0, a=0  (lam-mu), and [chi,a]=0 (lam-theta)')
u=np.linalg.qr(cr(3,3))[0]
chi=[u@np.diag([0,rng.normal(),rng.normal()])@u.conj().T for _ in range(6)]
w0=np.array([u[:,0]*(1.3+.2j),u[:,0]*(.4-.7j)])
a0=[u@np.diag(rng.normal(size=3))@u.conj().T for _ in range(4)]
pr={'ll':-C1,'tt':-1,'a':-1,'m':-2j,'1':1j,'2':1j}
tests={'printed':pr,'c_m=-2':dict(pr,m=-2),'c_m=+2':dict(pr,m=2),'c_m=-2,tt flipped':dict(pr,m=-2,tt=1)}
for wb in('consistent','flipped'):
  for nm,c in tests.items():
    K,n=Kmat(c,reading(wbar=wb),chi,w0,a0); Q=K@K.conj().T; nn=n
    print(wb,nm,'lam-mu %.3f'%np.linalg.norm(Q[:nn,2*nn:]),'lam-theta %.3f'%np.linalg.norm(Q[:nn,nn:2*nn]))
