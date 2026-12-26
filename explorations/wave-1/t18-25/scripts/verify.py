"""Decisive check for T18-25. Runs in seconds: python verify.py
Fields are explicit matrices with rational entries and potentials are typed from the papers, so
nothing here is shared with criteria.py/audit.py. Every line is exact unless marked numerical."""
from fractions import Fraction as F
from sympy import Rational as R, sqrt, Matrix, eye, symbols, expand, simplify, I
import numpy as np
fails = []
def check(name, ok):
    print(('ok    ' if ok else 'FAIL  ') + name)
    if not ok: fails.append(name)
pos = lambda *xs: all(bool(simplify(x) > 0) for x in xs)
nn = lambda *xs: all(bool(simplify(x) >= 0) for x in xs)
tr = lambda M: simplify(M.trace())
dag = lambda M: M.H
ip = lambda a, b: (a.H*b)[0]

print('0. Planted error: 2006 two-doublet criterion, example from 2603.08139')
n = symbols('n', real=True); a, b = Matrix([n, 0]), Matrix([n - I, 0]); d = a - b
check('V = 2 Im(P1^dag P2) + |P1-P2|^4 equals 1 - 2n on P1=(n,0), P2=(n-i,0): unbounded though V4 >= 0',
      expand(2*(ip(a, b) - ip(b, a))/(2*I) + ip(d, d)**2 - (1 - 2*n)) == 0)

print('1. Two doublets, 2203.11462v6 Theorem 1 (false pass)')
L1, L2, L3, L4, L5, L6, L7 = 1, 1, R(-3, 2), 4, 0, 1, 1
s, T = sqrt(L1*L2), L3 + L4 + L5
D = 4*(12*L1*L2 - 12*L6*L7 + T**2)**3 - (72*L1*L2*T + 36*L6*L7*T - 2*T**3 - 108*L1*L7**2 - 108*L6**2*L2)**2
check(f'published conditions (2)(i) all hold strictly, Delta = {D}', pos(D, L3 + 2*s, L3 + L4 - L5 + 2*s, T + 2*s, 6*s - T,
      2*sqrt(L1*L2*T + 2*L1*L2*s) - abs(L6*sqrt(L2) - L7*sqrt(L1))))
a, b = Matrix([0, 1]), Matrix([R(4, 5), R(-3, 5)]); z = ip(a, b); n1, n2 = ip(a, a), ip(b, b)
V = L1*n1**2 + L2*n2**2 + L3*n1*n2 + L4*z*z.conjugate() + R(L5)/2*(z**2 + z.conjugate()**2) + (L6*n1 + L7*n2)*(z + z.conjugate())
check(f'V4 = {V} < 0', V < 0)

print('2. Left-right model, 1907.07153v2 boxed conditions (false pass)')
l1, l2, l3, l4, r1, r2, r3, r4, a1, a3 = 1, 0, R(-24, 25), 0, 1, R(1, 10), 3, 0, R(-97, 50), R(31, 10)
g = [r1, r1 + r2, R(r3 + 2*r1, 4), (r3 - 2*abs(r4) + 2*(r1 + r2))/4]; f3 = l1 + l3 + 2*(l2 - abs(l4))
check('neither conditional branch applies (2*l2+l3 > |l4|, |4*l2| > |l4|)', not 2*l2 + l3 > abs(l4) and not abs(4*l2) > abs(l4))
check('published conditions all hold strictly', pos(l1, f3, *g,
      *[a1 + c + 2*sqrt(l1*q) for c in (0, a3) for q in (g[0], g[2])],
      *[a1 + a3/2 + 2*sqrt(l1*q) for q in (g[1], g[3])], a1 + a3/2 + 2*sqrt(f3*min(g))))
def VLR(P, DL, DR, l=(l1, l2, l3, l4, r1, r2, r3, r4, a1, a3)):
    l1, l2, l3, l4, r1, r2, r3, r4, a1, a3 = l; s2 = Matrix([[0, -I], [I, 0]]); Pt = s2*P.conjugate()*s2
    x, A, B, w = tr(dag(P)*P), tr(DL*dag(DL)), tr(DR*dag(DR)), tr(Pt*dag(P)); wb = tr(dag(Pt)*P)
    return simplify(l1*x**2 + l2*(w**2 + wb**2) + l3*w*wb + l4*x*(w + wb) + r1*(A**2 + B**2)
        + r2*(tr(DL*DL)*tr(dag(DL)*dag(DL)) + tr(DR*DR)*tr(dag(DR)*dag(DR))) + r3*A*B
        + r4*(tr(DL*DL)*tr(dag(DR)*dag(DR)) + tr(dag(DL)*dag(DL))*tr(DR*DR)) + a1*x*(A + B)
        + a3*(tr(P*dag(P)*DL*dag(DL)) + tr(dag(P)*P*DR*dag(DR))))
V = VLR(Matrix([[2, 0], [0, 1]]), Matrix([[0, 0], [0, 0]]), Matrix([[0, 0], [R(9, 5), 0]]))
W = VLR(Matrix([[1, 0], [0, 2]]), Matrix([[0, 0], [0, 0]]), Matrix([[0, 0], [R(9, 5), 0]])); V = min(V, W)
check(f'V4 = {V} < 0', V < 0)

print('3. Alternative left-right model, 2111.08582v2 boxed conditions and 2605.20794 (false pass)')
l1, l2, r1, r2, a1, a2, a3 = 1, R(-2, 5), 1, 3, R(-9, 10), 0, 0
check('published conditions, and the extra ones in 2605.20794, all hold', pos(l1, l1 + l2, r1, r1 + r2, l1 + 2*l2,
      *[a1 + c + sqrt(l1*q) for c in (a2, a3) for q in (r1, R(r1 + r2, 2))]) and r2 >= r1 and l2 <= 0 and a2 - a3 >= 0)
def VAL(P, cL, cR):
    s2 = Matrix([[0, -I], [I, 0]]); Pt = s2*P.conjugate()*s2; x, A, B = tr(dag(P)*P), ip(cL, cL), ip(cR, cR)
    return simplify(l1*x**2 + l2*tr(dag(Pt)*P)*tr(dag(P)*Pt) + r1*(A**2 + B**2) + 2*r2*A*B + 2*a1*x*(A + B)
        + 2*a2*((dag(cL)*P*dag(P)*cL)[0] + (dag(cR)*dag(P)*P*cR)[0]) + 2*a3*((dag(cL)*Pt*dag(Pt)*cL)[0] + (dag(cR)*dag(Pt)*Pt*cR)[0]))
V = VAL(eye(2), Matrix([0, 0]), Matrix([0, R(4, 3)]))
check(f'V4 = {V} < 0', V < 0)

print('4. Compact 341 model, 2206.05024 eq. (az) and 2002.08758 (false pass and false alarm)')
def V341(l, e, r, c):
    n = [ip(e, e), ip(r, r), ip(c, c)]; m = lambda u, v: ip(u, v)*ip(v, u)
    return (l[0]*n[0]**2 + l[1]*n[1]**2 + l[2]*n[2]**2 + l[3]*n[0]*n[1] + l[4]*n[0]*n[2] + l[5]*n[1]*n[2]
            + l[6]*m(r, e) + l[7]*m(c, e) + l[8]*m(r, c))
l = [1, 1, 1, R(1, 10), R(1, 10), R(1, 10), R(1, 10), -3, R(1, 10)]
check('published conditions hold: l1,l2,l3 > 0, l4+2, l4+l7+2 > 0, and l5,l6,l7 > 0 (first case of 2002.08758)',
      pos(l[0], l[1], l[2], l[3] + 2, l[3] + l[6] + 2, l[4], l[5], l[6]))
e = Matrix([1, 0, 0, 0]); V = V341(l, e, 0*e, e); check(f'V4 = {V} < 0', V < 0)
l = [1, 1, 1, 0, R(-1, 10), 3, 0, 0, 0]
check('2002.08758 rejects l5 = -1/10, l6 = 3 (it demands l6 < 2)', l[4] < 0 and not l[5] < 2*sqrt(l[1]*l[2]))
x, y, zz = symbols('x y z', nonnegative=True)
check('but V4 = (x - z/20)^2 + 399/400 z^2 + y^2 + 3yz, positive for x,y,z >= 0',
      expand((x - zz/20)**2 + R(399, 400)*zz**2 + y**2 + 3*y*zz - (x**2 + y**2 + zz**2 - x*zz/10 + 3*y*zz)) == 0)

print('5. Scotogenic model plus singlet, 2606.26752v2 eq. (bfb) (false pass)')
l1, l2, l3, l4, l5, l6, l7, l8 = 4, 4, R(-3, 2), 5, R(1, 10), 4, R(-3, 2), R(-3, 2); s = sqrt(l1*l2)
la = R(3, 4)*l6 + l3*l6/s + l7*sqrt(R(l6, l1)) + l8*sqrt(R(l6, l2))
check('published conditions all hold strictly', pos(l1, l2, l6, l8 + s/2, l7 + s/2, l3 + s/2, l3 + l4 + s/2 - l5/2, la*s/l6 + l4 - l5/2))
H, E_, S = Matrix([0, 1]), Matrix([1, 0]), 1; h, e2, z = ip(H, H), ip(E_, E_), ip(H, E_)
V = R(l1, 4)*h**2 + R(l2, 4)*e2**2 + l3*h*e2 + l4*z*z.conjugate() + l5/4*(z**2 + z.conjugate()**2) + R(l6, 4)*S**4 + l7*h*S**2 + l8*e2*S**2
check(f'V4 = {V} < 0', V < 0)

print('6. Higgs plus two real singlets, 2011.11262v2 final conditions (false alarm)')
h, p, q = symbols('h p q', real=True); h20, h11, h02 = 1, 0, -1
check('published cases both fail: lH20 = 1, lH02 = -1', not (h20 >= 0 and h02 >= 0) and not (h20 < 0 and h02 < 0))
check('but V4 = (H + (p^2-q^2)/2)^2 + 3/4 (p^2+q^2)^2 + p^2 q^2 > 0', expand(h**2 + h*(p**2 - q**2) + p**4 + 2*p**2*q**2 + q**4
      - ((h + (p**2 - q**2)/2)**2 + R(3, 4)*(p**2 + q**2)**2 + p**2*q**2)) == 0)

print('7. Edge case only: 331 model, 2001.08550, with its cubic term')
t = symbols('t', positive=True); r = [t**2]*3
V4 = sum(ri**2 for ri in r) - r[0]*r[1] - r[0]*r[2] - r[1]*r[2]
check('l_i = 1, l_ij = -1, zeta = 0: V4 = 0 along three orthogonal equal triplets, cubic term ~ t^3 is then unopposed', expand(V4) == 0)

print('8. Masses at the wanted vacuum (numerical): are the two left-right points excluded by tachyons?')
def hess(V, v0, h=1e-2):
    n = len(v0); H = np.zeros((n, n)); E = np.eye(n)*h
    d = lambda k: np.array([[(V(v0 + k*(E[i] + E[j])) - V(v0 + k*(E[i] - E[j])) - V(v0 - k*(E[i] - E[j])) + V(v0 - k*(E[i] + E[j])))/(4*k*k*h*h) for j in range(n)] for i in range(n)])
    return (4*d(1) - d(2))/3                                   # exact for quartic polynomials
s2 = np.array([[0, -1j], [1j, 0]]); c2 = lambda v: (v[0::2] + 1j*v[1::2])/np.sqrt(2); T_ = lambda M: np.trace(M)
def spectrum(V, v0, ng, name):
    n = len(v0); g = np.array([(V(v0 + 1e-3*e) - V(v0 - 1e-3*e))/2e-3 for e in np.eye(n)])
    m = np.linalg.eigvalsh(hess(V, v0)); z = np.sum(abs(m) < 1e-4)
    print('      ', name, 'masses^2:', np.round(m, 3)); check(f'{name}: stationary, {ng} Goldstones, all other masses^2 positive', abs(g).max() < 1e-4 and z == ng and m.min() > -1e-4)
def VL(v, l=(1, 0, -.96, 0, 1, .1, 3, 0, -1.94, 3.1), k=1., vR=5.):
    l1, l2, l3, l4, r1, r2, r3, r4, a1, a3 = l; w = c2(v); P = w[:4].reshape(2, 2)
    tri = lambda u: np.array([[u[0]/np.sqrt(2), u[1]], [u[2], -u[0]/np.sqrt(2)]]); L, Rr = tri(w[4:7]), tri(w[7:10])
    Pt = s2@P.conj()@s2; x, A, B = [np.sum(abs(M)**2) for M in (P, L, Rr)]; W = T_(Pt@P.conj().T)
    V4 = (l1*x*x + 2*l2*(W*W).real + l3*abs(W)**2 + 2*l4*x*W.real + r1*(A*A + B*B) + r2*(abs(T_(L@L))**2 + abs(T_(Rr@Rr))**2) + r3*A*B
          + a1*x*(A + B) + a3*(T_(P@P.conj().T@L@L.conj().T) + T_(P.conj().T@P@Rr@Rr.conj().T)).real)
    return V4 - (l1*k*k + a1*vR**2/2)*x - (r1*vR**2 + a1*k*k/2)*(A + B)
v0 = np.zeros(20); v0[0] = 1; v0[18] = 5; spectrum(VL, v0, 6, 'left-right point')
def VA(v, k=4.):
    l1, l2, r1, r2, a1, a2, a3 = 1, -.4, 1, 1 + k/2, -.9, 0, 0; mu3 = -k*np.sqrt(2); vu, vL, vR = 1, 1, 2
    w = c2(v); P = w[:4].reshape(2, 2); L, Rr = w[4:6], w[6:8]; Pt = s2@P.conj()@s2; x, A, B = [np.sum(abs(M)**2) for M in (P, L, Rr)]
    m1 = l1*vu**2 + a1*(vL**2 + vR**2) + mu3*vL*vR/(np.sqrt(2)*vu); m2 = (vL**2 + vR**2)*r1 + a1*vu**2
    return (l1*x*x + l2*abs(T_(Pt.conj().T@P))**2 + r1*(A*A + B*B) + 2*r2*A*B + 2*a1*x*(A + B) + 2*mu3*(L.conj()@P@Rr).real
            - m1*x - m2*(A + B))
e = [13.2 + sg*np.sqrt((5 - .8 - 3 - 6)**2 + 16*1.8**2) for sg in (1, -1)] + [1.8 + 1 + sg*abs(1.8 - 1) for sg in (1, -1)]
check('alternative left-right point: unitarity bounds e1 to e14 of 2605.20794 hold', max(map(abs, e)) < 8*np.pi and max(.9, 1, 3, .2, .6, abs(2*3 - 3)) < 4*np.pi)
v0 = np.zeros(16); v0[6] = 1; v0[10] = 1; v0[14] = 2; spectrum(VA, v0, 6, 'alternative left-right point')
print('\nALL CHECKS PASS' if not fails else f'\n{len(fails)} FAILED: {fails}')
raise SystemExit(bool(fails))
