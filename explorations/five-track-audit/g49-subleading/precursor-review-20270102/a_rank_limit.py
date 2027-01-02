#!/usr/bin/env python3
"""Controls for the large-rank, weak-coupling and SU(N) steps of GIANT-PAPER-DRAFT
(hostile review A).  Uses only a_finite_rank.py from this folder.  Nonzero exit on failure."""
import sys, math
from fractions import Fraction as Fr
import a_finite_rank as a            # first: it sets single-threaded linear algebra
import numpy as np, mpmath as mp, sympy as sp
check = a.check
def direct_J(N, A, B, sig, SU=False, nodes=60):
    """Unreduced definition of J_N: marked roots, truncated dressed characteristic polynomial."""
    import itertools
    t, w = np.polynomial.hermite_e.hermegauss(nodes); t = t*sig; w = w/w.sum()
    idx = np.array(list(itertools.combinations(range(nodes), N))).T; x = t[idx]; W = np.prod(w[idx], axis=0)
    for i in range(N):
        for j in range(i): W = W*(x[i]-x[j])**2
    W = W/W.sum(); X = x-x.mean(axis=0) if SU else x; var = sig**2*(1+1/N) if SU else sig**2
    pw = [sum(xx**J for xx in X).astype(complex) for J in range(1, N+1)]
    D = a.D_from_powers(pw, N, var); num = 0; dis = 0
    for l in range(N):
        v = X[l]; wl = 1
        for j in range(N):
            if j != l:
                s = (X[l]-X[j])/1j; wl = wl*(s+A)*(s+B)/(s*(s+A+B))
        sh = [pw[J-1]-(v**J+(v+1j*(A+B))**J-(v+1j*A)**J-(v+1j*B)**J) for J in range(1, N+1)]
        num = num+(W*D*wl*a.D_from_powers(sh, N, var)).sum(); dis = dis+(W*wl).sum()
    return num/(W*D*D).sum()-dis
def weak_exact(N, k):
    """(7.1) and (3.6) in exact rationals"""
    A, B = sp.symbols('A B'); C = A+B
    last = sum(B**j*A**(N+1-j) for j in range(N+2))/C**(N+1)
    Jn = 1+sum(sp.binomial(N, j)*sp.binomial(2*j, j)*(-A*B/C**2)**j for j in range(N+1))-2*last
    tot = 0
    for p in range(1, k+1):
        if k % p == 0 and p*p <= k:
            q = k//p; at = {A: p, B: q}
            if p == q: tot += -sp.Rational(2, p)*Jn.subs(at)
            else: tot += -sp.Rational(2*(p+q), k)*Jn.subs(at)+sp.Rational(2*(q-p), k)*(p*sp.diff(Jn, A)-q*sp.diff(Jn, B)).subs(at)
    return sp.nsimplify(tot)
def residue_weak(N, A, B):
    """the displayed residue formula above (7.1), coded from its first line, exact"""
    z, v = sp.symbols('z v'); A, B = sp.Integer(A), sp.Integer(B); C = A+B; r = A*B/C
    R = lambda s: (s+A)*(s+B)/(s*(s+C))
    # [v^N t^N] B0(z+v)(R(z+1/t)-1)/(1-vt) = sum_m r_m [v^m] B0(z+v)
    b = sp.Integer(1)/R(z); tot = 0
    for m in range(1, N+1):
        rm = r*((-z)**(m-1)-(-(z+C))**(m-1))
        tot += rm*sp.diff(b, z, m)/sp.factorial(m)
    return sp.nsimplify(sp.residue(sp.cancel(sp.together(R(z)**(N+1)*tot)), z, 0)/r)
def closed(N, A, B):
    A, B = sp.Integer(A), sp.Integer(B); C = A+B
    return 1+sum(sp.binomial(N, j)*sp.binomial(2*j, j)*(-A*B/C**2)**j for j in range(N+1))-2*sum(B**j*A**(N+1-j) for j in range(N+2))/C**(N+1)
def rect_big(k, N, y, full=True):
    tot = 0; nd = 4                     # small circle: J varies like exp(const*delta*sqrt N)
    def J(A, B):
        sig = 1/math.sqrt(4*math.pi*y); M = 2*N+100
        return 1+a.U(N+1, A, B, sig, M, 240)-a.U(N, A, B, sig, M, 240)-2*full*a.T_U(N, A, B, sig)
    for i in range(nd):
        d = .03*np.exp(2j*math.pi*(i+.31)/nd); e, f = 1+d, 1-d
        for p in range(1, k+1):
            if k % p == 0: q = k//p; tot += 2*(q*f-p*e)/(k*e*f*(e-f))*J(p*e, q*f)/nd
    return tot.real
def bounds(A, B, sig, n, us):
    """(5.3)-(5.4): constants gamma, K by scan, then the three inequalities"""
    C = A+B; s = np.concatenate([np.linspace(-60, 60, 24001), [1e4, 1e6]]); L = 1/(1+s*s); g = -A*B/(s*s+C*C/4)
    gam = ((1-abs(1+g))/L).min()*.999; K = (abs(g)/L).max()*1.001
    t, w = a.gh(2*n+150); psi = a.hermfun(n+1, t)*np.sqrt(w); ok = gam > 0
    for u in us:
        Lu = 1/(1+(u-sig*t)**2); gg = -A*B/((u-sig*t)**2+C*C/4); T = np.eye(n+1)+(psi*gg)@psi.T
        M = (Lu*(psi[:n]**2)).sum(); m = (Lu*psi[n]**2).sum(); E = math.exp(-gam*M/2)
        d0, d1 = np.linalg.det(T[:n, :n]), np.linalg.det(T); sv = np.linalg.svd(T[:n, :n], compute_uv=False)
        adj = np.prod(np.sort(sv)[1:])
        ok &= sv[0] <= 1+1e-12 and (1-sv**2).sum() >= gam*M-1e-12 and abs(d0) <= E+1e-14 and adj <= math.exp(.5)*E+1e-14
        ok &= abs(d1-d0) <= (K+K*K)*math.exp(.5)*E*m+1e-14
    return ok
if __name__ == '__main__':
    for N, s, ref in [(2, .37, {0: 0.2668231907633227, 1: 0.3557642543511221}), (3, .31, {0: 0.5526026157888753, 1: 0.6693348995929180})]:
        y = 1/(4*math.pi*s*s)
        for SU in (0, 1):
            dj = direct_J(N, 1.3, .9, s, SU, 70 if N == 2 else 40)
            check(f'J N={N} SU={SU}: unreduced vs manuscript value', dj, ref[SU], 1e-8)
            check(f'J N={N} SU={SU}: unreduced vs (4.4)/(6.2)', dj, a.J(N, 1.3, .9, y, SU), 1e-8)
    zA, zB = 1.1+.1j, 2.1-.15j
    check('J_2 at complex shifts', direct_J(2, zA, zB, .3), a.J(2, zA, zB, 1/(4*math.pi*.09)), 1e-8)
    check('J symmetric', a.J(3, 1.3, .9, 1.), a.J(3, .9, 1.3, 1.), 1e-10)
    for N in (2, 3, 4):
        for A, B in ((1, 1), (1, 2), (2, 3)):
            check(f'(7.1) N={N} A={A} B={B}: residue formula vs closed form', float(residue_weak(N, A, B)-closed(N, A, B)), 0, 0)
    for N, c1, c2 in [(2, Fr(-3, 4), Fr(-40, 81)), (3, Fr(-11, 8), Fr(-800, 729)), (4, Fr(-115, 64), Fr(-32440, 19683))]:
        w1, w2 = weak_exact(N, 1), weak_exact(N, 2); print('   exact', N, w1, w2)
        check(f'table N={N} k=1', float(w1-sp.Rational(c1.numerator, c1.denominator)), 0, 0)
        check(f'table N={N} k=2', float(w2-sp.Rational(c2.numerator, c2.denominator)), 0, 0)
    for N in (2, 3):
        v = [a.localisation(2, N, yy, nodes=24).real for yy in (40., 80., 160.)]   # expansion in 1/y
        check(f'table N={N} k=2 from all coloured partitions, y=40,80,160 extrapolated', (v[0]-6*v[1]+8*v[2])/3, float(weak_exact(N, 2)), 1e-4)
    check('bounds (5.4), complex shifts', float(all(bounds(A, B, .2821, n, np.linspace(0, 12, 25)) for A, B in ((1, 1), (1.02+.05j, 2-.06j)) for n in (3, 12, 40))), 1., 0)
    print('T_N omitted in the next lines: it is exponentially small but like (B/C)^N until N is large')
    print('large rank: sqrt(N)[C_k+2 sigma_{-1}(k)] against minus one half of the weight-3/2 mode')
    for k, y in ((1, 1.), (2, 1.), (4, 2.), (6, 2.)):
        s1 = sum(1/d for d in range(1, k+1) if k % d == 0); s2 = sum(1/d**2 for d in range(1, k+1) if k % d == 0)
        mode = 4/math.gamma(1.5)*k*s2*math.sqrt(y)*float(mp.besselk(1, 2*mp.pi*k*y)*mp.exp(2*mp.pi*k*y))
        v = []
        for N in (30, 60): c = rect_big(k, N, y, False); v.append(math.sqrt(N)*(c+2*s1)); print(f'   k={k} y={y} N={N}: C={c:.8f} scaled={v[-1]:.6f}')
        check(f'k={k} y={y} N=30 rectangle formula vs 2603.20083 (33)', rect_big(k, 30, y), a.spectral(k, 30, y), 1e-6)
        ext = 2*v[1]-v[0]                 # next correction is O(1/N) relative to the scaled value
        check(f'k={k} y={y} extrapolated N^-1/2 coefficient', ext, -mode/2, 4e-3)
    T = [abs(a.T_SU(N, 1., 2., .2821, 200)) for N in (4, 9, 16, 25, 36)]
    print('   |T_SU| at N=4,9,16,25,36:', ' '.join(f'{x:.2e}' for x in T)); check('T_SU decreasing', float(all(x > 2*z for x, z in zip(T, T[1:]))), 1., 0)
    print('FAILED '+', '.join(a.fails) if a.fails else 'all rank-limit controls pass'); sys.exit(bool(a.fails))
