"""Referee 3: tests of Theorem 1 for moving parts. Written blind to the authors' scripts.
(a) counterexample to 'no more than its STARTING VALUE': contrast=|Tr B| can start at 0 and rise.
(b) random search for a violation of the corrected bound |Tr B(t)| <= ||B(0)||_1 exp(-2k M^2/V t_apart)."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(3); tn=lambda A:np.linalg.svd(A,compute_uv=False).sum()
# (a) uniform ball (density never changes, N=M^2/V exactly) with one internal two-level label.
k=0.3; t=1.; B=0.5*np.array([[0,1],[0,0]],complex)   # branches carry orthogonal labels: Tr B=0
sx=np.array([[0,1],[1,0]],complex); U2=expm(-1j*np.pi/2*sx*t)  # H1=0, H2 flips the label
Bt=np.exp(-2*k*t)*B@U2.conj().T
print("(a) contrast before %.3f, after %.3f, claimed ceiling %.3f, corrected ceiling %.3f"%(2*abs(np.trace(B)),2*abs(np.trace(Bt)),0,2*tn(B)*np.exp(-2*k*t)))
# (a') rigid SAME H on both sides can also do it if N differs between internal states
# (b) body = n cells; configuration i has cell masses m_i (sum M, unit volume cells, V=n)
worst=0; worst_start=0
for trial in range(400):
    n=rng.integers(2,5); D=rng.integers(2,7); m=rng.dirichlet(np.ones(n)*rng.uniform(.3,5),size=D); V=n
    N=np.diag((m**2).sum(1)); assert (np.diag(N)>=1/V-1e-12).all()
    dt=.01; B=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)) if trial%2 else None
    if B is None: A=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)); B=A@A.conj().T      # common internal state
    B/=tn(B); b0=tn(B); tr0=abs(np.trace(B)); kap=rng.uniform(.2,3); T=0
    h=[ (lambda X:(X+X.conj().T)*rng.uniform(0,8))(rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))) for _ in range(4)]
    for s in range(120):
        w=np.cos(.1*s); H1=h[0]+w*h[1]; H2=h[2]+w*h[3]
        if 30<=s<90:   # apart: cross term zero
            L=expm((-1j*H1-kap*N)*dt); Rr=expm((-1j*H2-kap*N)*dt); B=L@B@Rr.conj().T; T+=dt
        else:          # overlapping with random shift of cells: Schur multiplier exp(-k|m_i-m'_j|^2)
            sh=int(rng.integers(0,n)); G=np.array([[((m[i]-np.roll(m[j],sh))**2).sum() for j in range(D)] for i in range(D)])
            B=expm(-1j*H1*dt)@(B*np.exp(-kap*G*dt))@expm(1j*H2*dt)
    c=np.exp(-2*kap/V*T); worst=max(worst,tn(B)/(b0*c))
    if trial%2: worst_start=max(worst_start,abs(np.trace(B))/(tr0*c))
    else: assert abs(np.trace(B))<=tr0*c*(1+1e-9)
print("(b) largest ||B(t)||_1/corrected ceiling: %.4f (must be <=1)"%worst)
print("    largest |Tr B(t)|/(claimed ceiling, generic start): %.2f (claim FAILS if >1)"%worst_start)
