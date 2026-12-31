"""Challenge to agentK B4/B6: general-k local density from the full matrix-model fermion pencil,
versus Euler form from a finite-difference curvature of the quotient metric (no structural curvature formula used).
usage: k3.py k seed"""
import sys,itertools,numpy as np
from math import factorial,pi,log
from eh_limit import EPS,tau,sig,s0,EB
from scipy.linalg import null_space
k=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); zeta=1.
# orthonormal hermitian basis, traceless first, identity last
T=[]
for i in range(k):
    for j in range(i+1,k):
        E=np.zeros((k,k),complex);E[i,j]=1; T+=[(E+E.T)/2**.5,(1j*(E-E.T))/2**.5]
for d in range(1,k):
    T.append(np.diag([1.]*d+[-d]+[0]*(k-d-1)).astype(complex)/np.sqrt(d*(d+1)))
T.append(np.eye(k,dtype=complex)/np.sqrt(k)); T=np.array(T); n=k*k-1; N=k*k
co=lambda x,y:x@y-y@x
nb=4*n+4*k
def unpack(v):
    return np.einsum('mt,tij->mij',v[:4*n].reshape(4,n),T[:n]),(v[4*n:4*n+2*k]+1j*v[4*n+2*k:]).reshape(2,k)
def pack(a,w): return np.concatenate([np.einsum('mij,tji->mt',a,T[:n]).real.ravel(),w.real.ravel(),w.imag.ravel()])
def bil(v1,v2): # symmetric bilinear form of the moment map
    a,w=unpack(v1);b,u=unpack(v2);out=[]
    for c in range(3):
        W=np.einsum('aj,ab,bi->ij',w.conj(),tau[c],u)+np.einsum('aj,ab,bi->ij',u.conj(),tau[c],w)
        A=sum(1j*EB[c,m,q]*(co(a[m],b[q])+co(b[m],a[q])) for m in range(4) for q in range(4) if EB[c,m,q])
        out+=[np.einsum('ij,tji->t',(W+A)/2,T).real]
    return np.concatenate(out)
I=np.eye(nb)
Bten=np.array([[bil(I[i],I[j]) if j<=i else np.zeros(3*N) for j in range(nb)] for i in range(nb)]); Bten=Bten+np.transpose(Bten,(1,0,2)); 
for i in range(nb): Bten[i,i]/=2
mom=lambda v:np.einsum('i,ijc,j->c',v,Bten,v)
dm=lambda v:2*np.einsum('i,ijc->cj',v,Bten)
target=np.zeros(3*N); target[3*N-1]=zeta*np.sqrt(k)     # zeta * 1 along c=3
Gt=[]                                                 # gauge generators as linear maps on v
for t in range(N):
    cols=[]
    for i in range(nb):
        a,w=unpack(I[i]); cols.append(pack(np.array([1j*co(T[t],x) for x in a]),1j*np.einsum('ij,aj->ai',T[t],w)))
    Gt.append(np.array(cols).T)
Gt=np.array(Gt)
v=rng.normal(size=nb)*.8
for it in range(200):
    r=mom(v)-target
    if abs(r).max()<1e-14: break
    v=v-np.linalg.lstsq(dm(v),r,rcond=None)[0]
z=v; print('k',k,'rows',8*n+8*N+8*k,'moment residual',abs(mom(z)-target).max())
V=np.einsum('tij,j->it',Gt,z); G=V.T@V; Gi=np.linalg.inv(G); D=dm(z)
print('dm dm^T = 4 G x 1_3:',abs(D@D.T-4*np.kron(np.eye(3),G)).max(),' G eig',np.linalg.eigvalsh(G)[[0,-1]])
H=null_space(np.vstack([D,V.T])); d=H.shape[1]; print('dim M_k =',d)
# --- finite-difference curvature of quotient metric, chart u -> z+H u + D^T c(u)
def metric(u):
    x=z+H@u
    for it in range(30):
        r=mom(x)-target
        if abs(r).max()<1e-15: break
        x=x-D.T@np.linalg.solve(dm(x)@D.T,r)
    Dx=dm(x); J=H-D.T@np.linalg.solve(Dx@D.T,Dx@H)
    Vx=np.einsum('tij,j->it',Gt,x); JV=J.T@Vx
    return J.T@J-JV@np.linalg.solve(Vx.T@Vx,JV.T)
def fd(h):
    e=np.eye(d)*h; g0=metric(np.zeros(d)); P=[metric(e[i]) for i in range(d)]; M=[metric(-e[i]) for i in range(d)]
    dg=np.array([(P[i]-M[i])/(2*h) for i in range(d)])
    dd=np.zeros((d,)*4)
    for i in range(d):
        dd[i,i]=(P[i]+M[i]-2*g0)/h**2
        for j in range(i):
            dd[i,j]=dd[j,i]=(metric(e[i]+e[j])+metric(-e[i]-e[j])-metric(e[i]-e[j])-metric(e[j]-e[i]))/(4*h*h)
    return dg,dd
h=.01; (d1,D1),(d2,D2)=fd(h),fd(h/2); dg=(4*d2-d1)/3; dd=(4*D2-D1)/3
Gam=.5*(np.einsum('iaj->aij',dg)+np.einsum('jai->aij',dg)-np.einsum('aij->aij',dg))
R=.5*(np.einsum('jkil->ijkl',dd)+np.einsum('iljk->ijkl',dd)-np.einsum('ikjl->ijkl',dd)-np.einsum('jlik->ijkl',dd))
R=R+np.einsum('mjk,mil->ijkl',Gam,Gam)-np.einsum('mjl,mik->ijkl',Gam,Gam)
print('fd curvature: Ricci/|R|',abs(np.einsum('ijil->jl',R)).max()/abs(R).max())
def sgn(m1,m2):
    s=0;m=m1>>1
    while m: s+=bin(m&m2).count('1'); m>>=1
    return -1 if s&1 else 1
def mul(x,y):
    o={}
    for m1,c1 in x.items():
        for m2,c2 in y.items():
            if not m1&m2: o[m1|m2]=o.get(m1|m2,0)+c1*c2*sgn(m1,m2)
    return o
# Euler form = Pf(R_ab/2pi), R_ab=1/2 R_abij e^i e^j
Om=[[{(1<<i)|(1<<j):R[a,b,i,j]/(2*pi) for i in range(d) for j in range(i+1,d)} for b in range(d)] for a in range(d)]
def pf(ix):
    if not ix: return {0:1.}
    tot={}
    for q in range(1,len(ix)):
        t=mul(Om[ix[0]][ix[q]],pf(ix[1:q]+ix[q+1:]))
        for m,c in t.items(): tot[m]=tot.get(m,0)+(-1)**(q-1)*c
    return tot
euler=pf(list(range(d)))[(1<<d)-1]
# --- matrix-model fermions
a,w=unpack(z); wl=np.einsum('ab,bi->ai',-EPS,w); wb=w.conj(); nf=2*n+2*k
as_=np.einsum('mab,mij->abij',np.array(sig),a)
L=np.zeros((2*N,nf),complex)
for ad in range(2):
    for t in range(N):
        for b in range(2):
            for u in range(n): L[ad*N+t,b*n+u]=-np.trace(sum(EPS[al,b]*co(T[u],as_[al,ad]) for al in range(2))@T[t])
        L[ad*N+t,2*n:2*n+k]=1j*wb[ad]@T[t]; L[ad*N+t,2*n+k:]=1j*T[t]@wl[ad]
LL=L@L.conj().T; print('L L^+ = G x 1_2:',abs(LL-np.kron(np.eye(2),G)).max())
z_=float(sys.argv[3]) if len(sys.argv)>3 else 1.
K=[]
f=np.array([[[np.trace(T[u]@co(T[t],T[v_])) for v_ in range(n)] for u in range(n)] for t in range(N)])
for t in range(N):
    M=np.zeros((nf,nf),complex)
    for al in range(2):
        for b in range(2): M[b*n:(b+1)*n,al*n:(al+1)*n]+=z_*EPS[al,b]*f[t]
    M[2*n+k:,2*n:2*n+k]+=2j*T[t]           # mubar^j mu_i (T)_j^i
    K.append((M+M.T)/2)
K=np.array(K)
ker=null_space(L,rcond=1e-9); m0=ker.shape[1]
Mx=np.hstack([L.conj().T@np.linalg.inv(LL),ker]); jac=1/np.linalg.det(Mx)**4/np.linalg.det(G)**4
kk=np.einsum('ai,tab,bj->tij',ker,K,ker)
S4=.5*np.einsum('tu,tij,ukl->ijkl',Gi,kk,kk)
q={}
from eh_limit import PERM
for (p,sg) in PERM:
    for i,j,r,s in itertools.product(range(m0),repeat=4):
        g=[p[0]*m0+i,p[1]*m0+j,p[2]*m0+r,p[3]*m0+s]; inv=sum(g[x]>g[y] for x in range(4) for y in range(x+1,4))
        m=sum(1<<x for x in g); q[m]=q.get(m,0)+sg*(-1)**inv*S4[i,j,r,s]
nq=2*(k-1); full=(1<<(4*m0))-1
if k==2: top=mul(q,q)[full]/2
else:
    q2=mul(q,q); top=sum(c*q2[full^m]*sgn(m,full^m) for m,c in q2.items() if full^m in q2)/factorial(4)
fib=top*jac
print('fibre integral',fib,' (16pi^2)^(k-1) e =',(16*pi**2)**(k-1)*euler,' RATIO',(fib/((16*pi**2)**(k-1)*euler)))
# --- full pencil Pfaffian (C->0) at random chi against its kernel reduction, including sign
from eh_limit import tau as _t
eta=np.zeros((3,4,4)); eb=np.zeros((3,4,4))
for c in range(3):
    for x in range(3):
        for y in range(3): eta[c,x,y]=eb[c,x,y]=(c-x)*(x-y)*(y-c)/2
    eta[c,3,c]=1;eta[c,c,3]=-1;eb[c,3,c]=-1;eb[c,c,3]=1
Sg=np.concatenate([eta.astype(complex),1j*eb])
def pfaff(A):  # elimination with pivoting; returns (phase, log abs)
    A=A.copy();ph=1;lg=0
    while len(A):
        j=1+np.argmax(abs(A[0,1:]))
        if j!=1: A[[1,j]]=A[[j,1]];A[:,[1,j]]=A[:,[j,1]];ph=-ph
        p=A[0,1]; ph=ph*p/abs(p); lg+=log(abs(p))
        x,y=A[0,2:].copy(),A[1,2:].copy(); A=A[2:,2:]+(np.outer(y,x)-np.outer(x,y))/p*1
    return ph,lg
for tr in range(2):
    chi=rng.normal(size=(6,N)); Kc=sum(np.kron(Sg[c],np.einsum('t,tij->ij',chi[c],K)) for c in range(6))
    # exponent: psi^T Kc psi - lambda L psi ; order (lambda, psi) grouped by SU(4) index
    n1=4*nf;n2=8*N; A=np.zeros((n1+n2,)*2,complex); A[n2:,n2:]=2*Kc; X=-np.kron(np.eye(4),L); A[:n2,n2:]=X; A[n2:,:n2]=-X.T
    red=2*sum(np.kron(Sg[c],np.einsum('t,tij->ij',chi[c],kk)) for c in range(6))
    ph1,l1=pfaff(A); ph2,l2=pfaff(red); jj=jac*np.linalg.det(G)**4; ph2*=jj/abs(jj); l2+=log(abs(jj))
    print(' full',len(A),'-row Pf / reduced Pf =',ph1/ph2*np.exp(l1-l2))
