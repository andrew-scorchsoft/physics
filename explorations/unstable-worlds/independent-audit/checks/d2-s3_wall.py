# Global problem: interior ball + wall d.o.f. + exterior shell.  Tests the comparison theorem and exhibits when it fails.
import numpy as np
from scipy.linalg import eigh, eigvals
from s1_thresholds import ball, theta
rng=np.random.default_rng(1)
def fe(a,b,m2,N):
    h=(b-a)/N; x=np.linspace(a,b,N+1); xm=x[:-1]+h/2; S4=np.sinh(xm)**4; S2=np.sinh(xm)**2
    K=np.zeros((N+1,N+1)); W=np.zeros((N+1,N+1))
    for i in range(N):
        K[i:i+2,i:i+2]+=S4[i]*(np.array([[1,-1],[-1,1]])/h+m2*h/6*np.array([[2,1],[1,2]]))
        W[i:i+2,i:i+2]+=S2[i]*h/6*np.array([[2,1],[1,2]])
    return K,W
def low(K,W,n=1): return eigh(K,W,eigvals_only=True,subset_by_index=[0,n-1])
nu=1.7889; m2=-4-nu**2; rw=3.0; N=120
K1,W1=fe(1e-3,rw,m2,N); MD=low(K1[:-1,:-1],W1[:-1,:-1])[0]
print(f'nu={nu} rho_w={rw} (rho*={ball(nu):.3f}): interior Dirichlet M2_D={MD:.4f}')
# second bulk field with m2=+3 inside, both fields outside (shell to rho_c, free there), 6 wall fields, arbitrary mixing
K2,W2=fe(1e-3,rw,3.,N); K3,W3=[q[:-1,:-1] for q in fe(rw,rw+1.2,m2,61)]; K4,W4=[q[:-1,:-1] for q in fe(rw,rw+1.2,3.,61)]
from scipy.linalg import block_diag
worst=-1e99; vals=[]
for t in range(60):
    nw=6; K=block_diag(K1,K2,K3,K4,np.zeros((nw,nw))); W=block_diag(W1,W2,W3,W4,np.zeros((nw,nw)))
    n1=N+1; idx=[N,n1+N,2*n1,2*n1+61]+list(range(2*n1+122,2*n1+122+nw))   # boundary values and wall fields
    # continuity NOT imposed (jumps allowed); arbitrary real symmetric wall potential of any sign, positive wall kinetic matrix
    sc=10**rng.uniform(0,6); B=rng.normal(size=(10,10)); V=sc*(B+B.T); 
    
    if t%3: V=10**rng.uniform(3,10)*B@B.T    # stabilising walls of increasing strength
    G=rng.normal(size=(10,10)); Z=10**rng.uniform(-3,3)*G@G.T
    K[np.ix_(idx,idx)]+=V; W[np.ix_(idx,idx)]+=Z
    vals.append(low(K,W)[0])
vals=np.array(vals); print('largest ten lowest-M2 values:',np.round(np.sort(vals)[-10:],3)); print('60 random passive mixing walls: max over walls of lowest M2 = %.4f (theorem: <= M2_D=%.4f) ->'%(vals.max(),MD), 'OK' if vals.max()<=MD+1e-6 else 'VIOLATED')
# below threshold a passive wall CAN remove it
rs=2.0; K,W=fe(1e-3,rs,m2,N)
def withA(A): 
    k=K.copy(); k[-1,-1]+=A; return low(k,W)[0]
from scipy.optimize import brentq
def Dint(r): # sinh^4 R'/R at M2=0
    f=lambda r:(np.sin(nu*r)*np.cosh(r)-nu*np.cos(nu*r)*np.sinh(r))/np.sinh(r)**3
    return np.sinh(r)**4*(f(r+1e-5)-f(r-1e-5))/2e-5/f(r)
Ac=brentq(withA,-1e3,1e5); print(f'rho_w={rs}<rho*: critical wall mass term A_c: FE {Ac:.3f}, formula -D_int(0) {-Dint(rs):.3f}  (interior only); A>A_c removes the mode')
# ghost wall: Z<0.  2x2 model says: need A<0 (ghost M2=A/Z>0) and strong enough mixing
print('ghost walls (Z<0): scan for complete removal of growing modes')
for rg in (2.4,2.6,3.0):
    Kc,Wc=fe(1e-3,rg,m2,60); found=[]
    for A in np.concatenate((-10**np.linspace(1,6,41),10**np.linspace(1,6,21))):
        for Z in -10**np.linspace(-1,5,41):
            k=Kc.copy(); w=Wc.copy(); k[-1,-1]+=A; w[-1,-1]+=Z
            ev=eigvals(k,w); lam=-1.5+np.sqrt(2.25-ev+0j)
            if lam.real.max()<1e-9: found.append((A,Z,np.sort(ev.real)[:3],abs(ev.imag).max()))
    print(f'  rho_w={rg}: {len(found)} of 2542 grid points have NO growing mode', found[:2])
