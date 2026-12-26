"""Numerical checks for REPORT.md. Run: OMP_NUM_THREADS=1 python check.py
Conventions: hbar=c=1, one space dimension, f(t,x)=int dw dk/(2pi)^2 e^{-iwt+ikx} f(w,k)."""
import numpy as np
from scipy.linalg import expm
rng = np.random.default_rng(0)

# ---- 1. Model A: damped field with a bath at every point (homogeneous) ------
def modelA(w, k, m=1.0, g=0.6):
    """Wightman matrix of (phi, C) at (w,k), and commutator FT <[C,phi]>."""
    D = k*k + m*m - w*w - 1j*g*w
    phi = np.sqrt(2*g)/D              # phi = phi_coef * J_in
    out = np.conj(D)/D                # J_out = out * J_in
    v = np.array([phi, out])
    W = np.outer(v, v.conj())*max(w, 0)      # W_JJ = w theta(w)
    W[1, 1] += abs(w)*(w < 0)                # mirror bath, opposite commutator
    return W, np.sqrt(2*g)*w/D
worst = 0; comm = 0; rec = 0; wrong = 0
for _ in range(4000):
    w, k = rng.normal(size=2)*3
    W, r = modelA(w, k); Wm, _ = modelA(-w, -k)
    worst = min(worst, np.linalg.eigvalsh(W)[0])
    com = W - Wm.T                           # FT of commutator matrix
    rec = max(rec, abs(com[1, 1]))           # C commutes with itself
    comm = max(comm, abs(com[1, 0] - r))     # cross commutator = retarded kernel
    if w < 0: wrong = max(wrong, W[0, 0].real)  # negative-frequency matter
print("1. Model A: min eig %.1e, |[C,C]| %.1e, |[C,phi]-retarded| %.1e, W_phiphi(w<0) %.1e"
      % (worst, rec, comm, wrong))
W, _ = modelA(0.5, 2.0)
print("   W_phiphi at spacelike (0.5,2.0): %.4f  -> boosted observer finds negative energy" % W[0, 0].real)

# ---- 2. Localised detector: damping at one site of a chain ------------------
n, m2, gs = 41, 0.5, 0.8
K = np.diag(np.full(n, 2+m2)) - np.eye(n, k=1) - np.eye(n, k=-1)
s0 = n//2
G = np.zeros((n, n)); G[s0, s0] = gs; eps = 0.06   # eps: weak absorber = open ends
A = np.block([[np.zeros((n, n)), np.eye(n)], [-K, -G-eps*np.eye(n)]])
dw, Nw = 0.01, 2**14
ws = (np.arange(Nw)-Nw//2)*dw
mn = 0.; R = np.zeros((Nw, n), complex)
for i, w in enumerate(ws):
    Gr = np.linalg.inv(K - w*w*np.eye(n) - 1j*w*(G+eps*np.eye(n)))
    R[i] = np.sqrt(2*gs)*w*Gr[s0]            # FT of [J_out(t), phi_y(0)]
    if w > 0 and i % 16 == 0:                # ground state: W = theta(w)*commutator
        rho = (Gr-Gr.conj().T)/1j
        M = np.zeros((n+1, n+1), complex)
        M[0, 0] = w; M[0, 1:] = R[i]; M[1:, 0] = R[i].conj(); M[1:, 1:] = rho
        mn = min(mn, np.linalg.eigvalsh(M)[0])
def back(t, lam=0.02):                       # smoothed inverse transform
    return (np.exp(-1j*ws*t)*np.exp(-lam*ws**2)) @ R * dw/(2*np.pi)
bwd = max(abs(back(-t)).max() for t in (1.5, 3, 6))
errs = []
for t in (3., 6.):                           # compare with time-domain propagator
    tau = np.linspace(-1.2, 1.2, 121); gk = np.exp(-tau**2/(4*.02)); gk /= gk.sum()
    kern = sum(gk[j]*expm(A*(t-tau[j]))[n:, n:][s0] for j in range(len(tau)))
    errs.append(abs(back(t) - 1j*np.sqrt(2*gs)*kern).max())
print("2. Local detector: min eig %.1e, response before the operation %.1e, "
      "after %.3f, two methods differ by %.1e" % (mn, bwd, abs(back(3.)).max(), max(errs)))

# ---- 3. Near miss: retarded kernel exp(-a sqrt(k^2-w^2)) --------------------
def nearmiss(t, x, a, lam=.05, L=26, N=1301):
    # contour shifted to w+i*c: exact for a kernel analytic in the forward tube
    w = np.linspace(-L, L, N); d = w[1]-w[0]; c = .4
    Wg, Kg = np.meshgrid(w+1j*c, w, indexing="ij")
    z = np.sqrt(Kg**2-Wg**2+0j); z = np.where(z.real < 0, -z, z)
    f = np.exp(-a*z)*np.exp(-lam*(Wg**2+Kg**2))
    return [(np.exp(-1j*Wg*tt+1j*Kg*xx)*f).sum()*d*d/(2*np.pi)**2 for tt, xx in zip(t, x)]
a = 3.
pts = [(-3, 0), (0, 4), (3, 6), (1.0, 0), (3, 0), (5, 4), (4.5, 1)]
v = nearmiss([p[0] for p in pts], [p[1] for p in pts], a)
print("3. Near miss a=3 (smoothed over 0.3):")
for p, q in zip(pts, v): print("   t=%5.1f x=%4.1f proper time^2=%6.1f  response %9.2e" % (*p, p[0]**2-p[1]**2, q.real))
mn = 0.
for _ in range(4000):
    w, k = rng.normal(size=2)*2; p2 = w*w-k*k
    if p2 > 0:  F = 1j*np.exp(1j*a*np.sqrt(p2)*np.sign(w)); up = w > 0; Wpp = 1.*up; F = F*up
    else:       F = .5j*np.exp(-a*np.sqrt(-p2)); Wpp = .25*np.exp(-2*a*np.sqrt(-p2))
    mn = min(mn, np.linalg.eigvalsh(np.array([[1., F], [np.conj(F), Wpp]]))[0])
print("   min eig of (C, phi) matrix %.1e" % mn)

# ---- 4. Try to break the theorem: smallest forced leak -----------------------
# Functions on lattice points of a past cone of depth L; momentum is continuous
# (fine quadrature). Leak = share of the norm forced into the forbidden wedge.
# 0 would be a counterexample. (On a periodic grid with as many momenta as
# points, the two-frame case does give 0, purely by counting dimensions.)
print("4. Smallest forced leak into forbidden momenta (0 = counterexample):")
q = (np.arange(240)+.5)/240*2*np.pi-np.pi
Wq, Kq = np.meshgrid(q, q, indexing="ij")
for L in (1, 2, 3, 4):
    pts = [(-t, x) for t in range(L+1) for x in range(-t, t+1)]
    row = []
    for slope in (1., 1/3):
        gap = abs(Wq) < slope*abs(Kq)
        B = np.array([np.exp(1j*(Wq[gap]*t-Kq[gap]*x)) for t, x in pts])/240
        row.append(np.linalg.eigvalsh(B @ B.conj().T)[0])
    print("   depth %d  all frames %.1e   two frames %.1e   one frame 0 (no forbidden wedge)" % (L, *row))
