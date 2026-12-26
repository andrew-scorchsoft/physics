"""Second referee: brute-force test of Theorem 1 on the full 16-real-dimensional field space.

Nothing here uses the reduced variables (u, m, d, G) except predict(), which is the rule under test.
Test A (sharp): V4 = V0 + 2 a1 x T is linear in a1, so stability flips at
    a1* = sup over fields of -V0/(2 x T).
We maximise that ratio over raw complex fields and compare with the value the rule gives.
Test B (sign): random couplings, including ones that break condition 1; minimise V4 on the unit sphere.
Usage: python theorem1_brute.py [n_sharp] [n_sign] [seed]
"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import minimize
s2 = np.array([[0, -1j], [1j, 0]])
H = lambda M: M.conj().T

def split(v):
    z = v[:8] + 1j*v[8:]
    return z[:4].reshape(2, 2), z[4:6], z[6:]

def V(c, v):
    """V4 from raw matrices, term by term as in eq. (pot) of 2111.08582."""
    l1, l2, r1, r2, a1, a2, a3 = c
    P, L, R = split(v)
    Q = s2 @ P.conj() @ s2
    x = np.trace(H(P) @ P).real
    A, B = np.vdot(L, L).real, np.vdot(R, R).real
    q = lambda w, M: np.vdot(w, M @ w).real
    return (l1*x*x + l2*abs(np.trace(H(Q) @ P))**2 + r1*(A*A+B*B) + 2*r2*A*B + 2*a1*x*(A+B)
            + 2*a2*(q(L, P @ H(P)) + q(R, H(P) @ P)) + 2*a3*(q(L, Q @ H(Q)) + q(R, H(Q) @ Q)))

def VG(c, v):
    """Value and gradient. Uses |Tr Q^dag P| = 2|det P| and Q Q^dag = x - P P^dag; checked against V()."""
    l1, l2, r1, r2, a1, a2, a3 = c
    P, L, R = split(v)
    x = (abs(P)**2).sum(); A = (abs(L)**2).sum(); B = (abs(R)**2).sum()
    det = P[0, 0]*P[1, 1] - P[0, 1]*P[1, 0]
    PL = H(P) @ L; PR = P @ R
    nl = (abs(PL)**2).sum(); nr = (abs(PR)**2).sum()
    k = a2 - a3
    val = l1*x*x + 4*l2*abs(det)**2 + r1*(A*A+B*B) + 2*r2*A*B + 2*(a1+a3)*x*(A+B) + 2*k*(nl+nr)
    cof = np.array([[P[1, 1], -P[1, 0]], [-P[0, 1], P[0, 0]]]).conj()
    gP = (4*l1*x + 4*(a1+a3)*(A+B))*P + 8*l2*det*cof + 4*k*(np.outer(L, PL.conj()) + np.outer(PR, R.conj()))
    gL = (4*r1*A + 4*r2*B + 4*(a1+a3)*x)*L + 4*k*(P @ PL)
    gR = (4*r1*B + 4*r2*A + 4*(a1+a3)*x)*R + 4*k*(H(P) @ PR)
    g = np.concatenate([gP.ravel(), gL, gR])
    return val, np.concatenate([g.real, g.imag])

def crit_brute(c, rng, starts):
    """sup of -V0/(2xT) at a1 = 0."""
    c0 = list(c); c0[4] = 0.
    ix = np.r_[0:4, 8:12]; it = np.r_[4:8, 12:16]
    def f(v):
        val, g = VG(c0, v)
        x = v[ix] @ v[ix]; T = v[it] @ v[it]
        D = 2*x*T
        gD = np.zeros(16); gD[ix] = 4*T*v[ix]; gD[it] = 4*x*v[it]
        return val/D, g/D - val/D**2*gD
    best, arg = np.inf, None
    for _ in range(starts):
        r = minimize(f, rng.normal(size=16), jac=True, method="L-BFGS-B",
                     options=dict(maxiter=1500, ftol=1e-15, gtol=1e-10))
        if r.fun < best: best, arg = r.fun, r.x
    return -best, arg

def line3_active(c):
    l1, l2, r1, r2, a1, a2, a3 = c
    G = min(r1, (r1+r2)/2); d = abs(a2-a3)/2
    return l2 < 0 and d*d*l1 < G*l2*l2

def predict_crit(c):
    l1, l2, r1, r2, a1, a2, a3 = c
    G = min(r1, (r1+r2)/2); d = abs(a2-a3)/2
    lo = d - np.sqrt(l1*G)
    if line3_active(c): lo = max(lo, -np.sqrt((l1+l2)*(G+d*d/l2)))
    return lo - (a2+a3)/2

def rule(c):
    l1, l2, r1, r2, a1, a2, a3 = c
    if not (l1 > 0 and l1+l2 > 0 and r1 > 0 and r1+r2 > 0): return False
    return a1 > predict_crit(c)

if __name__ == "__main__":
    n1 = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    n2 = int(sys.argv[2]) if len(sys.argv) > 2 else 1200
    rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 11)
    e = 0.; eg = 0.
    for _ in range(50):
        c = rng.normal(size=7); v = rng.normal(size=16); val, g = VG(c, v)
        e = max(e, abs(val - V(c, v)))
        w = rng.normal(size=16); h = 1e-5
        eg = max(eg, abs((V(c, v+h*w) - V(c, v-h*w))/(2*h) - g @ w)/(1+abs(g @ w)))
    print(f"code self-check: value error {e:.1e}, gradient error {eg:.1e}")
    up = dn = 0.; act = 0
    for i in range(n1):
        l1 = 10**rng.uniform(-1, 1); l2 = l1*(rng.uniform(-.999, 0) if i % 4 else rng.uniform(0, 3))
        r1 = 10**rng.uniform(-1, 1); r2 = r1*rng.uniform(-.98, 3)
        G = min(r1, (r1+r2)/2)
        d = abs(l2)*np.sqrt(G/l1)*rng.uniform(0, 1.6)*rng.choice([-1, 1]); s = rng.normal()
        c = (l1, l2, r1, r2, 0., s+d, s-d)
        act += line3_active(c)
        b, _ = crit_brute(c, rng, 6); p = predict_crit(c); sc = np.sqrt(l1*G)
        up = max(up, (b-p)/sc); dn = max(dn, (p-b)/sc)
    print(f"A: {n1} coupling sets, line 3 active in {act}. Brute a1* minus rule, in units sqrt(l1 G): "
          f"max above {up:.1e}, max below {dn:.1e}")
    bad = stab = 0
    for i in range(n2):
        c = rng.normal(size=7)
        if i % 2: c[:4] = np.abs(c[:4]); c[1] *= -rng.uniform()*c[0]/max(c[1], 1e-9)
        if i % 4 == 1 and c[0]+c[1] > 0: c[4] = predict_crit(c) + rng.choice([-1, 1])*0.02
        best = np.inf
        def f(v):
            n = v @ v; val, g = VG(c, v)
            return val/n**2, g/n**2 - 4*val/n**3*v
        for _ in range(8):
            best = min(best, minimize(f, rng.normal(size=16), jac=True, method="L-BFGS-B").fun)
            if best < -1e-6: break
        st = rule(c); stab += st
        if st != (best > 0): bad += 1; print("  MISMATCH", list(c), st, best)
    print(f"B: {n2} random sets (a quarter within 0.02 of the edge), rule says stable for {stab}, mismatches {bad}")
