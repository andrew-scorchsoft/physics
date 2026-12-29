"""Quadratic model with commuting local constraints (A-THEOREM.md, section 4).

Fields (h_ij, pi_ij) and one vector (A_i, E_i). At wave vector k:
  pt_ij = pi_ij + s( sym d_i A_j - delta_ij d.A )
  H  = a (pt_ij^2 - b pt^2) - cR R2[h] + (e/2) E^2 + (f/4) F^2 - J.A
  G_i: J_i + 2 d_j pi_ij = 0        G_0: rho - s R1[h] + d.E = 0
R1, R2 = linear and quadratic parts of (sqrt g) R. All terms are local.
Checks: strict invariance, waves, sign of static energies, and the Einstein-aether map.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.linalg import null_space
rng = np.random.default_rng(7)
S = [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
B = []                                             # orthonormal symmetric basis
for i, j in S:
    M = np.zeros((3, 3)); M[i, j] = M[j, i] = 1 if i == j else 1/np.sqrt(2); B.append(M)
B = np.array(B); d = np.eye(3)

def build(k, a, b, cR, s, e, f):
    k2 = k @ k; K = 1j * k
    # maps from A (3) and h (6) in the basis B
    W = np.zeros((6, 3), complex)
    for n in range(3):
        v = d[n]; T = s * (0.5*(np.outer(K, v) + np.outer(v, K)) - d * (K @ v)); W[:, n] = np.einsum('aij,ij', B, T)
    tr = np.einsum('aii', B)
    KIN = 2*a*(np.eye(6) - b*np.outer(tr, tr))
    # potential -R2 = 1/2 h.G[h]:  1/4|dh|^2 - 1/2|d.h|^2 + 1/2 dh.d.h - 1/4|dtr|^2
    def V(h1, h2):
        D1, D2 = k@h1, k@h2; t1, t2 = np.trace(h1), np.trace(h2)
        return 2*(0.25*k2*np.sum(h1*h2) - 0.5*D1@D2 + 0.25*(t1*(k@D2) + t2*(k@D1)) - 0.25*k2*t1*t2)
    P = cR*np.array([[V(x, y) for y in B] for x in B])
    F = f*(k2*np.eye(3) - np.outer(k, k))
    n = 18; H = np.zeros((n, n), complex)          # order h, A, pi, E ; energy = 1/2 z^+ H z
    h, A, p, E = slice(0,6), slice(6,9), slice(9,15), slice(15,18)
    H[h,h] = P; H[p,p] = KIN; H[p,A] = KIN@W; H[A,p] = (KIN@W).conj().T
    H[A,A] = W.conj().T@KIN@W + F; H[E,E] = e*np.eye(3)
    R1 = np.array([-(k@x@k) + k2*np.trace(x) for x in B])
    G = np.zeros((4, n), complex)                  # G z = (J, rho)
    for i in range(3): G[i, p] = [-2*(K@x)[i] for x in B]
    G[3, h] = s*R1; G[3, E] = -K
    return H, G, k2

def omega(n=9):
    O = np.zeros((18, 18)); O[:9, 9:] = np.eye(9); O[9:, :9] = -np.eye(9); return O

def static(H, G, J, rho):
    rhs = np.array([*J, rho], complex); lin = np.zeros(18, complex); lin[6:9] = -J
    K = np.block([[H, G.conj().T], [G, np.zeros((4, 4))]])
    z = np.linalg.lstsq(K, np.concatenate([-lin, rhs]), rcond=None)[0][:18]
    return (0.5*z.conj()@H@z + (lin.conj()@z)).real

def positive(H, G):
    N = null_space(G); w = np.linalg.eigvalsh(N.conj().T@H@N); return w.min()

cnt = dict(stable=0, mass_attract=0, cur_repel=0, unstable=0); errs = np.zeros(5)
for trial in range(4000):
    k = rng.normal(size=3); k2 = k@k; khat = k/np.sqrt(k2)
    a, s, e, cR = np.exp(rng.normal(size=4)); f = rng.normal()*1.5; b = rng.uniform(-1, 1.2)
    cR *= rng.choice([1, 1, -1])
    H, G, _ = build(k, a, b, cR, s, e, f); O = omega()
    # strict invariance on the momentum/scalar flows: {H, G} = 0 as a matrix identity
    errs[0] = max(errs[0], np.abs(G@O@H).max()/np.abs(H).max()); errs[1] = max(errs[1], np.abs(G@O@G.conj().T).max())
    q = cR/(4*s*s)
    pos = positive(H, G) > -1e-9
    if not pos: cnt['unstable'] += 1; continue
    if min(cR, abs(e-q)) < 1e-3 or f < 1e-3: continue
    cnt['stable'] += 1
    v = np.cross(khat, rng.normal(size=3)); v /= np.linalg.norm(v)
    Em = static(H, G, 0*v, 1.); Ej = static(H, G, v, 0.)
    errs[2] = max(errs[2], abs(Em/(-(e*q/(e-q))/(2*k2)) - 1)); pred = (a - (1-a*s)**2/(a*s*s+f))/(2*k2)
    errs[3] = max(errs[3], abs(Ej-pred)*2*k2/a)
    cnt['mass_attract'] += Em < 0; cnt['cur_repel'] += Ej > 0
print(cnt); print("strict invariance %.1e, constraints commute %.1e, mass formula %.1e, current formula %.1e" % tuple(errs[:4]))

# Einstein-aether map: aether couplings -> model, then waves and alpha_1 against published formulas
worst = 0; shown = 0; tried = 0
while shown < 200:
    c1, c3, c4 = rng.uniform(-.6, .9, 3); c13, c14 = c1+c3, c1+c4; D = 2*c1-c1**2+c3**2
    if not (c13 < 1 and 0 < c14 < 2 and D > 0): continue
    s = 1.; cR = s; u = 1/(1-c13); a = u/s; q = 1/(4*s); e = q/(c14/2); f = (u*u*D-u*u)/a
    k = rng.normal(size=3); k2 = k@k; b = 0.2
    H, G, _ = build(k, a, b, cR, s, e, f); w = np.linalg.eigvals(omega()@H); w2 = np.sort(np.abs(w.imag))[::-1]**2/k2
    cT, cV = u, D/(2*c14*(1-c13))
    for c in (cT, cV): worst = max(worst, np.sort(np.abs(w2-c))[3]/c)     # 2 polarisations x (+-)
    v = np.cross(k, rng.normal(size=3)); v /= np.linalg.norm(v)
    mu = static(H, G, v, 0.)/(-4*static(H, G, 0*v, 1.)); alpha1 = 8*(mu-1)
    known = -8*(c3**2+c1*c4)/D; worst = max(worst, abs(alpha1-known)/(1+abs(known))); shown += 1
print("Einstein-aether: 200 random points, worst mismatch in tensor speed, vector speed, alpha_1: %.1e" % worst)

# one point with exact GR post-Newtonian drag, and one stable point with the wrong sign
for c1, c3, c4, tag in [(.2, 0., 0., "c1=.2 only"), (.1, -.1, 0.1, "graviton speed 1"), (-.1, .6, .5, "D259 point")]:
  
    D = 2*c1-c1**2+c3**2; print(tag, "drag/Einstein =", round(c1*(2-c1-c4)/D, 4))
