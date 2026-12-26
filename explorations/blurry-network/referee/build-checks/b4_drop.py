"""B4 with NO exactness assumption (3+1). Written by the referee, so NOT independently checked.

Setting. G = {n(y) b(a)}: y complex, a non-zero complex (|a| = boost, phase = turn), b(a) n(x) b(a)^-1 = n(a x).
So hg = n(y + a x) b(a a') for h = n(y) b(a), g = n(x) b(a'). Right-invariant measure: d2y d2a/|a|^2.
V(g) are unitaries on C^D (measurable in g, not assumed continuous). psi is the boosted link state.
F = {|y| <= Y, |a| = e^t, -T <= t <= 0}.  S = {n(x) b(1/c): x uniform on |x|<=1, c uniform on 1<=|c|<=2}.
ASSUME (A) average over h in F, g in S of |V(h)V(g)psi - V(hg)psi|^2 <= e^2.
If each V(g) takes each link state psi_w to within e' of psi_gw, then e <= 3e'.

Proof.
1. On L2(G; C^D) let (W(g)f)(h) = f(hg). This is an EXACT unitary representation. Let (Jv)(h) = |F|^-1/2 V(h)v
   on F, 0 elsewhere. J is an isometry. P = projection on its range, rank D. Psi = J psi.
2. <J V(g)psi, W(g)Psi> = average over h in F of 1[hg in F] <V(h)V(g)psi, V(hg)psi>. So its real part, averaged over g,
   is at least 1 - beta - e^2/2, where beta is the chance that hg leaves F. beta -> 0 for big T, Y (G is amenable).
   Hence avg |P W(g)Psi| >= 1 - beta - e^2/2.
3. W is exact, so W(n(x)) = exp(i x.K), and (up to multiplicity) (W(b(a))f)(k) = |a| f(a* k) on L2(d2k).
   K = 0 has no weight. Let eta be the share of Psi with |K| < Lam, and Psi' the rest. Then avg |P W(g)Psi'| >= 1-beta-e^2/2-sqrt(eta).
4. For any unit Phi, Plancherel in x and p = k/c give
   avg_S |<Phi, W(g)Psi'>|^2 <= (1/pi)(2 pi)^2 avg_c int |Phi(k)|^2 |Psi'(k/c)|^2/|c|^2 d2k <= 4 pi/(3 pi Lam^2) = 4/(3 Lam^2).
   Summing over D basis vectors of P: (1 - beta - e^2/2 - sqrt(eta))^2 <= 4D/(3 Lam^2).
   So D >= (3/4) Lam^2 (1 - beta - e^2/2 - sqrt(eta))^2.   [2+1: D >= (Lam/pi)(...)^2]
5. eta is fixed by overlaps, not assumed: <Psi, W(n(x))Psi> is within e (plus a tiny edge term, if the same error holds
   for h in F and these small n(x)) of <psi, V(n(x))psi>. If those are within e of the true r/sinh r, a Gaussian average over
   |x| ~ s e^-h bounds the weight below Lam = k e^h by exp(s^2 k^2/2)(Q(s) + 2e). QED

Note the sign: with b(a)n(x)b(a)^-1 = n(ax), K grows when |a|<1, so the boosted link is b(e^-h) on the link at rest.
F reaches rapidity h+T, so if h+T is the top speed the constant falls by exp(-2T); T is fixed, so the growth is unchanged.
"""
import numpy as np
from scipy.special import k0,k1
from scipy.integrate import quad
rng=np.random.default_rng(3)
# --- 1. averaging bound: avg over |x|<=1, a=1/c, c in [1,2] of |<Phi|n(x)b(a)|Psi>|^2 <= pi/Lam in 2+1, for any unit Phi, Psi living on |k|>=Lam
def sup1(Lam):
    k=np.linspace(Lam/2,8*Lam,1200); dk=k[1]-k[0]; x=np.linspace(-1,1,41); aa=np.linspace(1,2,41); E=np.exp(1j*np.outer(x,k)); out=[]
    for w in (.5,2,Lam/2):
        c=1.02*Lam+2*w; Ps=lambda q:np.where(q>=Lam,np.exp(-((q-c)/w)**2/2),0); nP=np.sqrt((Ps(k)**2).sum()*dk)
        M=np.concatenate([E*(Ps(k/a)/nP/np.sqrt(a))*np.sqrt(dk) for a in aa]); out.append(np.linalg.eigvalsh(M.conj().T@M/len(M))[-1] if len(M)>len(k) else np.linalg.norm(M,2)**2/len(M))
    return max(out)
for Lam in (5,10): print(f"2+1 averaging bound, Lam={Lam}: largest eigenvalue found {sup1(Lam):.4f} <= pi/Lam = {np.pi/Lam:.4f}")
# --- 2. boundary loss beta for F={|y|<=Y, t in [-T,0]}, by Monte Carlo
def beta(T,Y,n=2_000_000):
    t=-T*rng.random(n); y=Y*np.sqrt(rng.random(n))*np.exp(2j*np.pi*rng.random(n))
    x=np.sqrt(rng.random(n))*np.exp(2j*np.pi*rng.random(n)); s=np.log(np.sqrt(1+3*rng.random(n)))
    return 1-np.mean((np.abs(y+np.exp(t)*x)<=Y)&(t-s>=-T))
# --- 3. explicit constant for the link state 1/(u.n), using only pairwise overlaps r/sinh r
S=lambda k:k*k*(k1(k)**2-k0(k)**2)                 # share of |K|>k (rest frame)
Q=lambda s:1-quad(lambda k:s*s*k*np.exp(-s*s*k*k/2)*S(k),0,np.inf,limit=300)[0]
ov=lambda x:(lambda r:r/np.sinh(r) if r>1e-6 else 1.)(np.arccosh(1+x*x/2))
s=2.; print("check share formula: Gaussian average of overlaps",quad(lambda x:x/s/s*np.exp(-x*x/2/s/s)*ov(x),0,60)[0],"from share",Q(s))
for T,Y in ((4,4),(10,4),(20,4)):
    b=beta(T,Y)
    for e in (.02,.05,.1,.2):
        best=0;arg=None
        ss=np.geomspace(.5,600,60); qs=np.array([Q(z) for z in ss]) if 'QQ' not in globals() else QQ; QQ=qs
        for kk in np.geomspace(.0005,1,200):
            eta=min(1,(np.exp(np.minimum(ss**2*kk**2/2,50))*(qs+2*e)).min()); f=max(0,1-b-e*e/2-np.sqrt(eta)); 
            if .75*kk**2*f*f>best: best=.75*kk**2*f*f; arg=(kk,eta)
        print(f"T={T} Y={Y} beta={b:.3f} e={e}: D >= {best:.2e} e^(2h)",arg)

# --- 4. a real finite model with inexact null rotations: spins |m|<=L on the circle (2+1), V(g)=nearest unitary to the cut-down g
from scipy.linalg import svd
def sl(a,y): return np.array([[np.sqrt(a),y/np.sqrt(a)],[0,1/np.sqrt(a)]])   # n(y)b(a)
def rep(g,L,M):                                   # principal series s=0 on the projective line, k=O(1) at rest
    p=np.pi*(np.arange(M)+.5)/M; gi=np.linalg.inv(g); v=gi@np.array([np.cos(p),np.sin(p)]); q=np.arctan2(v[1],v[0]); J=1/(v**2).sum(0)
    m=np.arange(-L,L+1); F=np.exp(2j*np.outer(p,m)); return F.conj().T@(np.sqrt(J)[:,None]*np.exp(2j*np.outer(q,m)))/M
def pol(A): u,_,w=svd(A,lapack_driver='gesvd',check_finite=True); return u@w
def model(h,L,T,Y,n=40):
    M=int(max(12*L,14*np.exp(h+T+1))); e0=np.zeros(2*L+1); e0[L]=1; psi=rep(sl(np.exp(-h),0),L,M)@e0; kept=np.linalg.norm(psi)**2; psi/=np.linalg.norm(psi)
    def V(a,y): return pol(rep(sl(a,y),L,M))
    err=[]
    for _ in range(n):
        x=rng.uniform(-1,1); a=1/rng.uniform(1,2); t=-T*rng.random(); y=rng.uniform(-Y,Y); b=np.exp(t)
        err.append(np.linalg.norm(V(b,y)@(V(a,x)@psi)-V(a*b,y+b*x)@psi)**2)
    e=np.sqrt(np.mean(err)); K=[abs(np.vdot(psi,V(1,x)@psi)) for x in (3*np.exp(-h),10*np.exp(-h))]; return kept,e,K
print("finite 2+1 model at h=3.5 (e^h=33): cut L, D, D/e^h, weight kept, homomorphism error e on own states, |overlap| after null rotations 3e^-h, 10e^-h")
for L in (4,8,16,32,64,128):
    kp,e,K=model(3.5,L,1,2); print(f"  L={L:4d} D={2*L+1:4d} {(2*L+1)/np.exp(3.5):.2f} kept {kp:.3f} e={e:.3f} overlaps {K[0]:.3f} {K[1]:.3f}")
