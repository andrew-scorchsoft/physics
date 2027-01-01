#!/usr/bin/env python3
"""Checks for BLIND-ANNULUS.md.  W = coefficient of h = phi^2 in the exponent's annulus vertex, one D(-1), long stubs.
All correlators are free-field traces over the L0 = 0 strip states (bosonised ghosts).  Plane coordinate z, strip legs at 0 and infinity,
phi at A and B (same sign: one edge; opposite signs: one on each edge).  Changer on leg 1 (at 0) or 4 (at infinity) = contour average."""
import random, sympy as sp, numpy as np
from scipy.integrate import quad
random.seed(1)
R = sp.Rational
A, B, P, Q, y, w, t = sp.symbols('A B P Q y w t')
# ---------------------------------------------------------------- free-field traces at L0 = 0
def xe(xis, eta, st):                        # xis: one functional [(coef, x, derivative)], one eta.  st 0: e^-phi, 1: dxi e^-2phi, 2: eta
    k0 = lambda e: sum(k*(1/(x-e) if d == 0 else -1/(x-e)**2) for k, x, d in xis)
    if st == 0: return k0(eta)
    if st == 2: return k0(eta)-k0(sp.Integer(0))          # dxi at infinity contracts to 1 with each eta
    return k0(eta)+sum(k*(x if d == 0 else 1) for k, x, d in xis)/eta**2    # eta at infinity contracts to x with xi(x)
def ph(ch, st):
    q0 = (-1, -2, 0)[st]; r = 1
    for i, (q, z) in enumerate(ch):
        r *= z**(-q0*q)
        for q2, z2 in ch[i+1:]: r *= (z-z2)**(-q*q2)
    return r
G0 = lambda a, b: 1/(a-b); G1 = lambda a, b: (a-b)/(a*b)  # ten psi: ground state, and first excited part of the thermal two-point function
def psi(terms):
    g = l = 0
    for c, prs in terms:
        p = sp.prod([G0(*x) for x in prs]); g += c*p; l += 10*c*p
        for i in range(len(prs)): l += c*G1(*prs[i])*sp.prod([G0(*x) for j, x in enumerate(prs) if j != i])
    return g, l
tr = lambda ps, gh: ps[1]*gh(0)-ps[0]*(gh(1)+gh(2))       # 10 psi states minus the two ghost states
bc = lambda a, b: R(1, 2)*(a+b)/(a-b)
AB = psi([(1, [(A, B)])])
# one changer moved from B to P, the other on A
lam1 = sp.factor(B*tr(AB, lambda s: xe([(1, B, 0), (-1, P, 0)], A, s)*ph([(1, A), (-1, B)], s)))
T1 = sp.factor(A*B/(A-P)**2*tr(psi([(1, [(P, B)])]), lambda s: ph([(1, P), (-1, B)], s)))
T2 = sp.factor(P*B*tr(AB, lambda s: xe([(1, P, 1)], A, s)*ph([(1, A), (-1, B)], s)))
om = 8*A*B/(A-B)**2
# then the other changer moved from A to Q, with X at P
D = lambda F, p: (2*sp.diff(F, y)+sp.diff(F, w)).subs({y: p, w: p})
def lam2(b): return sp.factor(D(tr(AB, lambda s: xe([(1, A, 0), (-1, Q, 0)], y, s)*ph([(2, w), (-1, A), (-1, B)], s))*b*A*B/w**2, P))
LT, LA = lam2(bc(w, A)-bc(w, B)), lam2(sp.Integer(1))
M = A*B/(Q-P)**2*tr(psi([(10, [(Q, P), (A, B)]), (-1, [(Q, A), (P, B)]), (1, [(Q, B), (P, A)])]), lambda s: ph([(1, Q), (1, P), (-1, A), (-1, B)], s))
def Y(q, p):
    F = tr(AB, lambda s: xe([(1, q, 1)], y, s)*ph([(2, w), (-1, A), (-1, B)], s))*A*B*q/w**2
    return D(F*(bc(w, q)-bc(w, B)), p), D(F*(bc(w, A)-bc(w, q)), p)
Y1, Y2 = Y(Q, P), Y(P, Q)
worst = 0
for _ in range(12):
    r = {x: R(random.randint(1, 60), random.randint(1, 20)) for x in (A, B, P, Q)}
    if len(set(r.values())) < 4: continue
    c = [om-T1-A*sp.diff(lam1, A), -om+T1+T2-B*sp.diff(lam1, B),
         T1-(M-Y1[0]-Y2[0])-A*sp.diff(LT, A), -T1-T2-(-M-Y1[1]-Y2[1])-B*sp.diff(LT, B)]
    worst = max([worst]+[abs(float(e.subs(r))) for e in c])
assert worst < 1e-10
print('1  moving either changer changes the 2-form by d(vertical 1-form): 48 random tests, worst residual %.1e' % worst)
# ---------------------------------------------------------------- contour averages
c4, c1, v = sp.symbols('c4 c1 v')
def out(x, p, c):
    n, d = sp.fraction(sp.together(x)); return sp.factor(sp.div(sp.Poly(n, p), sp.Poly(d, p))[0].as_expr().subs(p, c))
def inn(x, p, c): return out(x.subs(p, 1/v), v, c)
sw = lambda e: e.subs({A: B, B: A}, simultaneous=True)
a4, a1 = out(lam1, P, c4), inn(lam1, P, c1)
b4, b1 = -sw(a4), -sw(a1)
assert sp.simplify(out(sp.limit(LT, Q, B), P, c4)-b4+a4) == 0 and sp.simplify(inn(sp.limit(LT, Q, B), P, c1)-b1+a1) == 0
sT = sp.factor(a4+inn(out(LT, P, c4), Q, c1)); sA = sp.factor(inn(out(LA, P, c4), Q, c1))
assert sp.simplify(sT-a1-out(inn(LT, P, c1), Q, c4)) == 0 and sp.simplify(sA-out(inn(LA, P, c1), Q, c4)) == 0
l0 = 4*(A+B)/(B-A)
assert all(sp.simplify(x) == 0 for x in (a4-l0-c4/B+4, a1-l0+c1*B-4, A*sp.diff(l0, A)-om))
print('2  averaged forms; both orders of moving two changers agree')
# cutting the circle at the other long strip: dlogA -> dlogA + dT, tests the dT piece against the dx piece
k4, k1 = sp.symbols('k4 k1'); e = sp.symbols('e', positive=True)
up = [sp.limit(x.subs({c4: k4*A, c1: k1/B}).subs({B: 1, A: 1/e}), e, 0) for x in (sT, sA)]
def mid(x):
    z = sp.together(x.subs({Q: 1/v, B: 1})); z = sp.factor(sum(sp.residue(sp.together(z/(v-k1)), v, p) for p in (0, 1, k1)))
    return sp.factor(sum(sp.residue(sp.together(z/(P-k4*A)), P, p) for p in (0, A, k4*A)))
dn = [sp.limit(mid(x).subs(A, e), e, 0) for x in (lam1+LT, LA)]
assert sp.simplify(up[0]-dn[0]+dn[1]) == 0 and sp.simplify(up[1]-dn[1]) == 0
assert sp.simplify(up[0]-dn[0]-dn[1]) != 0
print('3  same form from either cut of a circle with two long strips (opposite relative sign fails)')
# Ramond: pic -1/2 tower of gamma_0 summed with signs, one changer in the propagator, the other on a phi
ram = lambda X: -8*(A+B)*(R(1, 2)/(B-A)-1/((X-A)*(1+B/X)))
assert sp.simplify(sp.limit(ram(P), P, sp.oo)+l0) == 0 and sp.simplify(sp.limit(ram(P), P, 0)+l0) == 0
print('4  Ramond: 2-form -8 G, vertical form -4 coth, no constant')
# if the two-Ramond blob put its changer on a Ramond leg instead: same dT piece, but a new dx piece
rb = 16*(A+B)/(2*(A-B))*w*(w-A)**2*(w-B)**2/(A-B)/(A*B)*sum(k/((x-y)*(1+A*B*y/(w**2*x))) for k, x in ((1, A), (-1, Q)))*A*B/w**2
rT, rA = (sp.factor(sp.limit(sp.factor(-D(rb*b, P)), Q, 0)) for b in (-(bc(w, A)-bc(w, B)), sp.Integer(-1)))
rT, rA = -rT, -rA
assert sp.simplify(out(sp.factor(ram(P)+rT), P, c4)+l0) == 0 and sp.simplify(inn(sp.factor(ram(P)+rT), P, c1)+l0) == 0
r4, r1 = out(rA, P, c4), inn(rA, P, c1)
print('   changer on a Ramond leg: extra dx piece', r4)
# ---------------------------------------------------------------- geometry, done numerically for any choice of sewn legs
fl = {k: sp.lambdify((A, B, c4, c1), x, 'numpy') for k, x in dict(A4=a4, A1=a1, B4=b4, B1=b1, sT=sT, sA=sA, l0=l0, om=om, r4=r4, r1=r1).items()}
def mob(a, b, c):                            # matrix of the map a,b,c -> 0,1,oo (None = oo)
    if a is None: return np.array([[0, b-c], [1, -c]], float)
    if b is None: return np.array([[1, -a], [1, -c]], float)
    if c is None: return np.array([[1, -a], [0, b-a]], float)
    return np.array([[b-c, -a*(b-c)], [b-a, -c*(b-a)]], float)
ap = lambda m, z: m[0, 0]/m[1, 0] if z is None else (m[0, 0]*z+m[0, 1])/(m[1, 0]*z+m[1, 1])
def wm(j, t, q, c):                          # matrix of w_j (without the stub factor)
    E = [0., t, 1., None]; n = [E[(j+i) % 4] for i in range(3)]; m = mob(n[0], n[2], E[j-1]); tp = ap(m, n[1])
    return np.array([[0, q(tp)], [1, -c(tp)]]) @ m
def geo(t, a, b, s0, s4, q, c):
    E = [0., t, 1., None]; m = mob(E[s0-1], E[a-1], E[s4-1]); mi = np.linalg.inv(m)
    w0, w4 = wm(s0, t, q, c) @ mi, wm(s4, t, q, c) @ mi      # w0 = alpha Z/(gamma Z+delta), w4 = beta/(gamma Z+delta)
    return ap(m, E[a-1]), ap(m, E[b-1]), np.log(abs(w0[0, 0]/w0[1, 1]))+np.log(abs(w4[0, 1]/w4[1, 0])), -w4[1, 1]/w4[1, 0], -w0[1, 0]/w0[1, 1]
def weight(i, j, t):                         # section weights: 1/4 each
    first = {(1, 3), (1, 4), (2, 3), (2, 4)}; second = {(1, 2), (1, 3), (2, 4), (3, 4)}
    return .25 if (min(i, j), max(i, j)) in (first if t < .5 else second) else 0.
def one(t, a, b, s0, s4, q, c, stub):        # d/dt of: Neveu-Schwarz bulk + vertical, minus the Ramond total derivative of 4 coth(x/2) T
    d = 6e-4*min(t, 1-t) if abs(t-.5) > .01 else 1e-3; g = [geo(t+k*d, a, b, s0, s4, q, c) for k in (-2, -1, 1, 2)]
    f = lambda h: (h(g[0])-8*h(g[1])+8*h(g[2])-h(g[3]))/(12*d)
    z4 = geo(t, a, b, s0, s4, q, c); z = (z4[0], z4[1], z4[3], z4[4]); dT = f(lambda u: u[2]); dx = f(lambda u: np.log(abs(u[0]/u[1])))
    val = (z4[2]+2*stub)*fl['om'](*z)*dx-f(lambda u: (u[2]+2*stub)*fl['l0'](u[0], u[1], u[3], u[4]))
    for i, j, k in ((a, s4, 'A4'), (a, s0, 'A1'), (b, s4, 'B4'), (b, s0, 'B1')): val += weight(i, j, t)*fl[k](*z)*dT
    return val+weight(s0, s4, t)*(fl['sT'](*z)*dT+fl['sA'](*z)*dx), np.sign(z[0]*z[1])
def direct(same, cross, q, c, stub, cut=1e-3):             # all three curves together; log terms of the corners cancel between them
    def both(t):
        r = 0
        for legs, m in ((same, 2), (cross, 1)):
            x = lambda t: np.log(abs(np.divide(*geo(t, *legs, q, c)[:2]))); v, edge = one(t, *legs, q, c, stub)
            r += m*edge*np.sign(x(.6)-x(.4))*v
        return r
    X, H = np.polynomial.legendre.leggauss(60); V = []
    for k in (cut, cut/2):
        a, b = np.log(k), np.log(.5); u = np.exp(a+(b-a)*(X+1)/2); V.append(sum(h*(b-a)/2*v*(both(v)+both(1-v)) for h, v in zip(H, u)))
    return 2*V[1]-V[0]                       # linear in the cut
q0 = lambda t: np.sqrt(1-t+t*t); k0 = lambda t: .5+.25*t*(1-t)*(1-2*t)
S = {'I ': (q0, k0), 'II': (lambda t: q0(t)*(1+1.7*(t*(1-t))**2), lambda t: k0(t)+2.3*(t*(1-t))**2*(1-2*t))}
# closed functional: q(t), c(t) = 1/2 + gamma(t)
def func(q, c):
    def f(t):
        g = c(t)-.5; dL = (np.log(q(t+1e-4))-np.log(q(t-1e-4)))/2e-4
        return -t*(35-18*t+2*g)/(1-t)*dL+(g*(3-2*t)-g*g)/(1-t)**2
    return 9*np.log(2)-31/4+quad(f, 0, .5, epsabs=1e-11)[0]
for n, (q, c) in S.items():
    W = func(q, c)
    d = [direct((1, 2, 3, 4), (1, 3, 2, 4), q, c, 0.), direct((2, 3, 4, 1), (2, 4, 3, 1), q, c, 3.)]
    print('5 ', n, 'W = %.6f   direct, two choices of sewn legs and of stub:' % W, ['%.6f' % x for x in d])
    assert max(abs(x-W) for x in d) < 1e-5
# size of the Ramond choice: changer on the two Ramond legs (1/2 each) for t > 1/2 on one edge and all t across, section I
def ramond(t, q=q0, c=k0):
    r = 0
    for legs, m, on in (((1, 2, 3, 4), 2, t > .5), ((1, 3, 2, 4), 1, True)):
        if not on: continue
        d = 1e-4*min(t, 1-t); z = [geo(t+k*d, *legs, q, c) for k in (-1, 0, 1)]; x = [np.log(abs(u[0]/u[1])) for u in z]; u = z[1]
        o = np.sign(u[0]*u[1])*(1 if legs == (1, 3, 2, 4) else 1)*np.sign(x[2]-x[0])
        zz = (u[0], u[1], u[3], u[4]); r += m*o*(fl['r4'](*zz)+fl['r1'](*zz))/2*(x[2]-x[0])/(2*d)
    return r
print('6  shift of W_I if the Ramond blob used its Ramond legs there instead: %.4f' % quad(lambda t: ramond(t)+ramond(1-t), 1e-5, .5)[0])
print('all checks passed')
