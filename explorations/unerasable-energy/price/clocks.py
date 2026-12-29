"""(1) A fixed outside record of a whole block's energy with error eps costs one common time blur 1/(2 eps), whatever the number of clocks.
(2) If every cell's bare energy is recorded separately in a different factor, mean energy flow stops and the matter becomes featureless.
Independent of identity.py except for the Fisher formula, which is checked against explicit pointer states."""
import numpy as np
from identity_lib import qfi,best
rng=np.random.default_rng(11)
print("1. n equal spins, unit gap, all in |+>. Pointer: Gaussian amplitude of sd eps centred on the block energy")
eps=1.0
for n in (1,2,4,6,8,10):
    E=np.array([bin(i).count('1') for i in range(2**n)],float); a=np.ones(2**n)/2**(n/2)
    rho=np.outer(a,a)*np.exp(-(E[:,None]-E[None,:])**2/(8*eps**2)); d=-1j*(E[:,None]-E[None,:])*rho
    F=qfi(rho,d)
    # explicit pointer wavefunction on a grid: rms error of reading m for E, and rebuilt inside state
    m=np.linspace(-8,n+8,1601);dm=m[1]-m[0];chi=np.exp(-(m[None,:]-np.arange(n+1)[:,None])**2/(4*eps**2));chi/=np.sqrt((chi**2).sum(1,keepdims=True))
    from math import comb
    pe=np.array([comb(n,k) for k in range(n+1)])/2**n
    err=np.sqrt(sum(pe[k]*(chi[k]**2*(m-k)**2).sum() for k in range(n+1)))
    ov=chi@chi.T; bad=abs(rho*2**n-ov[E.astype(int)][:,E.astype(int)]).max()
    i1=2**(n-1); x1=2*sum(rho[i,i^1].real for i in range(0,2**n,2))
    rel=2*sum(rho[i,i^3].real*2 for i in range(2**n) if (i&3)==1) if n>1 else float('nan')
    print(f"   n={n:2d}: record sd {err:.4f}, floor Fisher/2 {np.sqrt(F)/2:.4f}, no-record value {np.sqrt(n)/2:.3f}; one clock's visibility {x1:.4f}; clock-clock coherence {rel:.4f}; pointer check {bad:.0e}")
print("   blur 1/(2 eps)=0.5 predicts visibility exp(-1/8) =",round(float(np.exp(-1/8)),4))
print("2. matter = 4 spins, cells h_x = bond + field terms, records in a separate factor")
X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1]);I=np.eye(2);n=4;D=2**n
def op(o,i):
    r=np.eye(1)
    for j in range(n): r=np.kron(r,o if j==i else I)
    return r
h=[(op(Z,x)@op(Z,x+1) if x<n-1 else 0)+1.05*op(X,x)+.5*op(Z,x) for x in range(n)]
Lsup=sum(np.kron(q@q,np.eye(D))+np.kron(np.eye(D),(q@q).T)-2*np.kron(q,q.T) for q in h)
ev=np.linalg.eigvalsh(Lsup);lam=ev[1];print(f"   smallest eigenvalues of sum ad(h)^2: {ev[0]:.1e}, {lam:.4f} (one zero: nothing commutes with every cell energy)")
bad=0;rows=[]
Htot=sum(h);w,V=np.linalg.eigh(Htot)
for t in (0,.3,1,3,10,30):
    # start from an inside state with energy flow, then let commuting-factor probes of strength t dephase each cell energy repeatedly
    P=np.zeros((D,D),complex);v=rng.normal(size=D)+1j*rng.normal(size=D);v/=np.linalg.norm(v)
    rho=.9*np.outer(v,v.conj())+.1*np.eye(D)/D
    steps=60
    for _ in range(steps):
        for q in h:
            e,U=np.linalg.eigh(q);r=U.conj().T@rho@U;rho=U@(r*np.exp(-t/steps*(e[:,None]-e[None,:])**2/2))@U.conj().T
    es=[];ok=True
    ww,VV=np.linalg.eigh(rho);psi=(VV*np.sqrt(np.clip(ww,0,None))).reshape(-1)     # purification, record factor of size D
    for q in h:
        e,_=best((np.kron(q,np.eye(D))@psi),psi,D,D);es.append(e)
    cur=[abs(np.trace(rho@(1j*(h[x]@h[x+1]-h[x+1]@h[x]))).real) for x in range(n-1)]
    lim=[2*min(es[x]*np.sqrt(np.trace(rho@h[x+1]@h[x+1]).real-np.trace(rho@h[x+1]).real**2),es[x+1]*np.sqrt(np.trace(rho@h[x]@h[x]).real-np.trace(rho@h[x]).real**2)) for x in range(n-1)]
    dist=np.linalg.norm(rho-np.eye(D)/D)**2;bound=4*ww.max()*sum(e*e for e in es)/lam
    ok=all(c<=l+1e-10 for c,l in zip(cur,lim)) and dist<=bound+1e-12
    print(f"   probe {t:5.1f}: worst cell error {max(es):.4f}  largest flow {max(cur):.4f} (limit {max(lim):.4f})  distance^2 from featureless {dist:.5f} <= {bound:.5f}  {'ok' if ok else 'FAIL'}")
print("3. the joint model's own tick counter: K equally spaced levels, slot tau=1")
for K in (2,3,8,64,1024):
    E=2*np.pi*np.arange(K)/K;amp=np.ones(K)/np.sqrt(K);ov=abs(np.sum(amp**2*np.exp(-1j*E)))
    print(f"   K={K:4d}: overlap of successive ticks {ov:.0e}, record error with no outside help {E.std():.4f}, floor pi/2 = {np.pi/2:.4f}")
