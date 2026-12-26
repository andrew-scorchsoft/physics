"""Second referee: brute-force test of Theorem 3 on raw triplet matrices.

Potential: 1907.07153 with alpha2 = beta_i = 0. The bidoublet P and T = Tr DL DL^dag + Tr DR DR^dag are fixed.
 full : minimise over all 12 real components of (DL, DR) with T fixed.
 k1   : one triplet off.  k2 : equal size and equal |Tr DD|/Tr DD^dag, separate orientations.
 k3   : unequal, smaller triplet has Tr DD = 0, larger one free (both ways round).
The three classes are minimised on actual matrices too, so no reduced formula enters the comparison.
A separate grid over (A, shapes) gives a third check. Usage: python theorem3_brute.py [n] [seed] [r4]
"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import minimize
sig = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
H = lambda M: M.conj().T
mat = lambda v: np.tensordot(v, sig, 1)/np.sqrt(2)      # traceless, Tr D D^dag = |v|^2, Tr D D = v.v

def V(c, P, vL, vR):
    r1, r2, r3, r4, al1, al3 = c
    DL, DR = mat(vL), mat(vR); tr = np.trace
    A = tr(DL@H(DL)).real; B = tr(DR@H(DR)).real; zL = tr(DL@DL); zR = tr(DR@DR)
    return (r1*(A*A+B*B) + r2*(abs(zL)**2+abs(zR)**2) + r3*A*B + 2*r4*(zL*np.conj(zR)).real
            + al1*tr(H(P)@P).real*(A+B) + al3*(tr(P@H(P)@DL@H(DL)) + tr(H(P)@P@DR@H(DR))).real)

def quad(M):
    """Hermitian K with v^dag K v = Tr M D D^dag."""
    return np.array([[np.trace(M@sig[j]@sig[i])/2 for j in range(3)] for i in range(3)])

def full_min(c, P, T, rng, starts):
    r1, r2, r3, r4, al1, al3 = c
    KL, KR = quad(P@H(P)), quad(H(P)@P); m0 = al1*(abs(P)**2).sum()*T
    def f(y):
        n = y@y; s = np.sqrt(T/n); w = (y[:6]+1j*y[6:])*s; a, b = w[:3], w[3:]
        A = (abs(a)**2).sum(); B = (abs(b)**2).sum(); za = a@a; zb = b@b; Ka = KL@a; Kb = KR@b
        val = (r1*(A*A+B*B)+r2*(abs(za)**2+abs(zb)**2)+r3*A*B+2*r4*(za*np.conj(zb)).real
               + al3*(np.vdot(a, Ka)+np.vdot(b, Kb)).real)
        ga = (4*r1*A+2*r3*B)*a+4*(r2*za+r4*zb)*a.conj()+2*al3*Ka
        gb = (4*r1*B+2*r3*A)*b+4*(r2*zb+r4*za)*b.conj()+2*al3*Kb
        g = np.concatenate([ga, gb]); g = np.concatenate([g.real, g.imag])
        return val+m0, s*(g-(g@y)/n*y)
    best = None
    for _ in range(starts):
        r = minimize(f, rng.normal(size=12), jac=True, method="L-BFGS-B", options=dict(ftol=1e-16, gtol=1e-11, maxiter=2000))
        if best is None or r.fun < best.fun: best = r
    y = best.x*np.sqrt(T/(best.x@best.x)); w = y[:6]+1j*y[6:]
    return best.fun, w[:3], w[3:]

def frame(p, q, th):
    """Unit complex v with |v.v| = |cos 2 th|, oriented by raw vectors p, q."""
    e1 = p/np.linalg.norm(p); e2 = q-(q@e1)*e1; e2 = e2/np.linalg.norm(e2)
    return np.cos(th)*e1+1j*np.sin(th)*e2

def class_min(c, P, T, kind, rng, starts, jac="2-point"):
    sq = np.sqrt; Z = np.zeros(3, complex)
    def build(y):
        a = lambda t: np.exp(1j*y[14])*frame(y[0:3], y[3:6], t); b = lambda t: frame(y[6:9], y[9:12], t)
        if kind == "1L": return sq(T)*a(y[12]), Z
        if kind == "1R": return Z, sq(T)*b(y[12])
        if kind == "2": return sq(T/2)*a(y[12]), sq(T/2)*b(y[12])
        B = T/2*np.sin(y[13])**2
        if kind == "3L": return sq(T-B)*a(y[12]), sq(B)*b(np.pi/4)
        if kind == "3R": return sq(B)*a(np.pi/4), sq(T-B)*b(y[12])
    f = lambda y: V(c, P, *build(y))
    return min(minimize(f, rng.normal(size=15), jac=jac, method="L-BFGS-B", options=dict(ftol=1e-15, gtol=1e-9)).fun for _ in range(starts))

def grid_min(c, P, T, n=81):
    """Third check: eigenvalues of D D^dag are A(1+-s)/2, |v.v|^2 = (1-s^2)A^2; worst orientation taken."""
    r1, r2, r3, r4, al1, al3 = c
    e = np.linalg.eigvalsh(P@H(P)); x = e.sum(); w = abs(al3)*(e[1]-e[0])/2
    A = np.linspace(0, T, 2*n-1)[:, None, None]; s = np.linspace(0, 1, n)[None, :, None]; t = np.linspace(0, 1, n)[None, None, :]
    B = T-A
    return (r1*(A*A+B*B)+r2*((1-s*s)*A*A+(1-t*t)*B*B)+r3*A*B+(al1+al3/2)*x*T-w*(s*A+t*B)).min()

def kinds_min(c, P, T):
    """Best of the three kinds from the reduced form, polished; for judging any gap the class search leaves."""
    from scipy.optimize import minimize_scalar as ms
    r1, r2, r3, r4, al1, al3 = c
    e = np.linalg.eigvalsh(P@H(P)); w = abs(al3)*(e[1]-e[0])/2; m0 = (al1+al3/2)*e.sum()*T
    def low(A):     # lowest single-triplet energy over s, no closed form for the branch: try both ends and the turning point
        c_ = [0., 1.] + ([min(1., max(0., -w/(2*r2*A)))] if A > 0 and r2 != 0 else [])
        return min(r1*A*A+r2*(1-s*s)*A*A-w*s*A for s in c_)
    k3 = lambda B: low(T-B)+r1*B*B-w*B+r3*B*(T-B)
    g = np.linspace(0, T/2, 401); i = min(range(401), key=lambda j: k3(g[j]))
    b = ms(k3, bounds=(g[max(i-1, 0)], g[min(i+1, 400)]), method="bounded", options=dict(xatol=1e-12)).fun
    return m0+min(low(T), 2*low(T/2)+r3*T*T/4, b, k3(g[i]))

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 45
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
    r4 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.
    e = 0
    for _ in range(20):
        c = np.r_[rng.normal(size=6)]; P = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2))
        E, a, b = full_min(c, P, 1.3, rng, 1); e = max(e, abs(E-V(c, P, a, b)))
    print(f"code self-check: {e:.1e}")
    need = {"1": 0, "2": 0, "3": 0}; low = -9; high = -9; gr = -9; kr = 0; worst = 0; retried = 0
    for i in range(n):
        P = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)); T = 10**rng.uniform(-.7, .7)
        if i % 3 == 0: c = rng.normal(size=6)*[1, 1, 1, 0, 1, 2]
        else:           # aim at the region where unequal pairs can win: r2 < 0, r3 between 2(r1+r2) and 2 r1
            r1 = rng.uniform(.2, 2); r2 = -r1*rng.uniform(.05, 1.3); e_ = np.linalg.eigvalsh(P@H(P))
            al3 = rng.choice([-1, 1])*abs(r2)*T*rng.uniform(0, 2.4)*2/(e_[1]-e_[0])
            r3 = rng.uniform(2*(r1+r2), 2*r1)
            if i % 3 == 2:   # my own reduction: unequal pairs win when q < w/(|r2|T) < 1, r3 = 2(r1+r2)+q|r2|
                q = rng.uniform(0, .8); r3 = 2*(r1+r2)+q*abs(r2)
                al3 = rng.choice([-1, 1])*abs(r2)*T*rng.uniform(q, 1)*2/(e_[1]-e_[0])
            c = np.array([r1, r2, r3, 0, rng.normal(), al3])
        c[3] = r4
        E, a, b = full_min(c, P, T, rng, 10)
        k = {"1": min(class_min(c, P, T, "1L", rng, 2), class_min(c, P, T, "1R", rng, 2)),
             "2": class_min(c, P, T, "2", rng, 3),
             "3": min(class_min(c, P, T, "3L", rng, 2), class_min(c, P, T, "3R", rng, 2))}
        tries = 0       # a class search can stick; give it more starts before calling anything a counterexample
        while min(k.values()) > E+1e-9*np.abs(c).max() and tries < 12:
            tries += 1
            for j, kk in (("1", "1L"), ("1", "1R"), ("2", "2"), ("3", "3L"), ("3", "3R")):
                k[j] = min(k[j], class_min(c, P, T, kk, rng, 2, "3-point"))
        retried += tries > 0
        sc = np.abs(c).max()*max(1, T, (abs(P)**2).sum())*T; mn = min(k.values())
        low = max(low, (mn-E)/sc); high = max(high, (E-mn)/sc)
        if r4 == 0: gr = max(gr, (E-grid_min(c, P, T))/sc)
        if r4 == 0: kr = max(kr, abs(E-kinds_min(c, P, T))/sc)
        w = [j for j in k if k[j] < mn+1e-7*sc]
        if len(w) == 1: need[w[0]] += 1
        if w == ["3"]: worst = max(worst, (min(k["1"], k["2"])-E)/sc)
    print(f"r4={r4}: {n} cases, scaled energies; {retried} needed extra class starts")
    print(f"  full minimum below the best class by at most {low:.1e}  (a counterexample would be clearly positive)")
    print(f"  full minimum above the best class by at most {high:.1e} (positive = the full search missed)")
    if r4 == 0: print(f"  full minimum above the grid minimum by at most {gr:.1e}")
    if r4 == 0: print(f"  full minimum against the three kinds in reduced form: largest difference {kr:.1e}")
    print(f"  cases where a class is the only winner: {need}; largest gain from class 3: {worst:.2e}")
