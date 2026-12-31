"""Do the two blind actions agree?  fermion/ (string disks) versus reduction/ (6D reduction + SUSY).
Same random complex backgrounds; compare (i) bosonic action, (ii) fermion determinant (= Pfaffian^2) with
Tr theta removed.  Fermion fields may be redefined, so only a background-independent ratio is required.
The two codes use opposite colour reading (w row / w column), so every colour matrix is transposed."""
import sys, os
H=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[H+'/fermion',H+'/reduction']
import numpy as np, susycheck as F, zm as R
rng=np.random.default_rng(7)
def bg(k): 
    z=lambda *s: rng.normal(size=s)+1j*rng.normal(size=s)
    return dict(x=z(6,k,k),a=z(4,k,k),w=z(2,1,k),v=z(2,k,1))
def setk(k):
    F.k=k; F.SH=dict(l=(2,4,k,k),t=(2,4,k,k),m=(4,1,k),b=(4,k,1)); F.NF=sum(int(np.prod(s)) for s in F.SH.values())
def proj(n0,k,N):            # orthonormal basis removing the 8 trace modes of theta, block starts at n0
    Q=[]
    e=np.eye(N)
    drop=np.zeros((8,N))
    for r in range(8):
        for i in range(k): drop[r,n0+r*k*k+i*k+i]=1/np.sqrt(k)
    u,s,vh=np.linalg.svd(drop); return vh[8:]
def kerF(c,b,k,sd=1,su=1):
    N=F.NF; E=np.eye(N,dtype=complex); U=[F.unpack(e) for e in E]; K=np.zeros((N,N),complex)
    # bilinear, so fill column by column using blocks
    for j in range(N):
        for i in range(N): K[i,j]=0
    f=lambda i,j: F.Sf(c,b,U[i],U[j],sd,su)
    for i in range(N):
        for j in range(N): K[i,j]=f(i,j)
    A=K-K.T; P=proj(8*k*k,k,N); return P@A@P.T
def kerR(c,b,k,tr=True,sd=1):   # sd: raising sign, wbar^x = sd*eps*wbar_x, must match the set compared
    ix=R.Idx(k); T=(lambda m:m.transpose(0,2,1)) if tr else (lambda m:m)
    wb=F.up(b['v'],sd)[:,:,0]; w=b['w'][:,0,:]
    s=R.structures(ix,T(b['x']),T(b['a']),w,wb); K=sum(c[n]*s[n] for n in c)
    A=K-K.T; P=proj(ix.off['th'][0],k,ix.n); return P@A@P.T
def bosR(b,sx,tr=True):
    T=(lambda m:m.transpose(0,2,1)) if tr else (lambda m:m)
    return R.SB(1.,T(b['x']),T(b['a']),b['w'][:,0,:],F.up(b['v'])[:,:,0],sx)
DER={'ll':-1,'tt':1,'a':1,'m':2,'1':1j,'2':1j}; PR={'ll':-1,'tt':-1,'a':-1,'m':-2j,'1':1j,'2':1j}
RED={'ll':1,'tt':1,'a':-1,'m':-2,'1':-1j,'2':-1j}
k=int(sys.argv[1]) if len(sys.argv)>1 else 2
setk(k); B=[bg(k) for _ in range(3)]
print("k =",k); print("bosonic action: S_disk(kappa)/S_reduction(sx=-1, the case its SUSY check verifies)")
for kap in (1,-1): print("  kappa=%+d"%kap,np.round([F.Sb(b,kap)/bosR(b,-1) for b in B],10))
def logdet(M): s,l=np.linalg.slogdet(M); return s,l
def ratios(K1,K2):
    q=[]
    for A,Z in zip(K1,K2):
        s1,l1=logdet(A); s2,l2=logdet(Z); q.append(s1/s2*np.exp(l1-l2))
    return np.array(q)/q[0]
kR={sd:[kerR(RED,b,k,sd=sd) for b in B] for sd in (1,-1)}
sets=[("disk derived",DER,1),("printed (4.11), uniform raising",PR,-1),("printed x i on ll,tt,a",dict(PR,ll=-1j,tt=-1j,a=-1j),-1),("disk derived, I2 -> -I2",dict(DER,m=-2),1)]
print("fermion determinant ratio to the reduction action, normalised to background 1 (1,1,1 = same action)")
for n,c,sd in sets: print("  %-34s"%n,np.round(ratios([kerF(c,b,k,sd) for b in B],kR[sd]),8))
# --- direct <a a w wbar> disk (disk/aaww_chichi.py): M_a^b = w_a wb^b + (sb_n sg_m)^b_a a_m a_n, colour column reading
def tl2(b,s=1):
    a=b['a'].transpose(0,2,1); w=b['w'][:,0,:]; wb=F.up(b['v'])[:,:,0]
    M=np.einsum('xi,yj->xyij',w,wb)+s*sum(np.einsum('xy,ij->xyij',(F.sgb[n]@F.sg[m]).T,a[m]@a[n]) for m in range(4) for n in range(4))
    M=M-np.einsum('xy,ccij->xyij',np.eye(2),M)/2
    return np.einsum('xyij,yxji->',M,M)/8
def red(b,sx): 
    P=R.moment(b['a'].transpose(0,2,1),b['w'][:,0,:],F.up(b['v'])[:,:,0],sx); return sum(np.trace(p@p) for p in P)/16
print("moment-map term, <aaww> disk / reduction: sx=-1 (SUSY):",np.round([tl2(b)/red(b,-1) for b in B],10)," sx=+1:",np.round([tl2(b)/red(b,1) for b in B],4))
# --- H1: rescale to C*V with chi=u chi', a=s X, w=t w', u^2=1/2, s^2=t^2=2C
C=3.7; c=lambda p,q:p@q-q@p; nrm=lambda z:np.trace(z.conj().T@z).real
chi,X,w,wb=R.rnd(k,rng); u,s,t=2**-.5,(2*C)**.5,(2*C)**.5
S=R.SB(C,u*chi,s*X,t*w,t*wb,-1)
PF=R.moment(X,w,wb,-1); W=R.moment(0*X,w,wb,-1); Fm=(PF-W)/2      # F^c = (1/2) of the [a,a] part
V=sum(nrm(c(chi[i],chi[j])) for i in range(6) for j in range(i))+sum(nrm(c(p,q)) for p in chi for q in X)
V+=sum(np.linalg.norm(p@w[y])**2 for p in chi for y in range(2))+sum(nrm(Fm[i]+W[i]/2) for i in range(3))
print("H1: S / (C V_0) at C=3.7, Hermitian fields:",np.round(S/(C*V),12))
