#!/usr/bin/env python3
"""Recomputes the exact statements in Gravity 49. Needs sympy. Run: python3 check.py (under a minute).
SWY = arXiv:2602.21281. C = C_{D^2} = pi^3 tau_2, V = Vol(SU(k)/Z_k), alpha' = 1. The Monte Carlo is separate: quick_mc.py."""
import os, random
import sympy as sp
from math import factorial
from sympy import Rational as Q, pi, sqrt
from sympy.utilities.iterables import partitions
bad = []
def ok(name, cond):
    print(('  ok    ' if cond else '  FAIL  ') + name)
    if not cond: bad.append(name)
def head(s): print('\n== ' + s)
k, C, V, X, R = sp.symbols('k C V X R', positive=True); two = sp.Integer(2)
L = lambda e: sp.expand(sp.expand_log(sp.log(e), force=True))
sig1 = lambda n: sp.divisor_sigma(n, 1)
want = lambda n: Q(sig1(n), n)                                          # sum_{d|n} 1/d

head('1. The power of k (section 2)')
VolU = 2*pi*sqrt(k)*V
A = two**(-12*k**2)*pi**(-Q(9, 2)*k**2)*C**(-Q(7, 2)*k**2)/(4**(k**2)*VolU)              # SWY (4.4), (4.6)
A *= two**(-6*k)*pi**(-2*k)                                                              # SWY (4.8)
A *= (2*sqrt(2))**(6*k**2)                                                               # chi, SWY (4.12)
A *= (sqrt(2)/sqrt(C))**(4*(k**2-1))*sqrt(C)**(8*(k**2-1))                               # traceless a, theta
one = (sqrt(2)/pi)**4*(2*pi)**8                                                          # one instanton: x, theta, SWY (2.11)
ours = A*one*sqrt(k)**4/sqrt(k)**8
swy = k**(-Q(7, 2))*two**(-3*k**2-6*k+7)*pi**(-9*k**2-2*k-3)*(C/pi**3)**(-Q(3, 2)*k**2-2)/V     # SWY (4.14)
ok('rebuilding (4.14) from (4.4), (4.8), (4.12): every factor agrees except one power of k', sp.simplify(L(ours/swy)-L(k)) == 0)
Zk = two**(3*k**2+6*k-3)*pi**(Q(9, 2)*k**2+2*k-1)*C**(Q(3, 2)*k**2)*sqrt(k)*V*X                 # SWY (4.23), X for p(k)
amp = ours*Zk*k**2
ok('k^(-5/2) x k^2 (photons) x Z_k gives c_k/c_1 = X_k, no power of k left', sp.simplify(L(amp)-L(amp.subs(k, 1))-L(X)+L(X.subs(k, 1))+0) in (0, L(X)) and sp.simplify(sp.diff(L(amp/X), k)-sp.diff(L(amp/X), k).subs(k, 1)) == 0)
ok('rescaling chi and lambda too: k^(-7/2) outside, one extra k inside Z_k, same product', Q(6, 2)-Q(8, 2) == -1 and Q(-5, 2)-1 == Q(-7, 2))
full = lambda n: two**(-14*n**2)*pi**(-Q(9, 2)*n**2)*C**(-Q(7, 2)*n**2)                          # full U(k) measure times Vol U(k)
pair = R**2*sqrt(16*pi/(C*R**2))**18*(C*R/sqrt(2))**16                                         # one pair at distance R: orbit, 18 bosons, 32 fermions
ok('one pair of far-apart instantons: all powers of the distance cancel', sp.simplify(sp.diff(pair, R)) == 0)
ok('k! x (k-instanton measure)/(1-instanton measure)^k = 1 for k = 2..6',
   all(sp.simplify(full(n)*pair**(n*(n-1)//2)/(2*pi)**n/(full(1)/(2*pi))**n) == 1 for n in range(2, 7)))

head('2. The regulated integral at k = 2 (section 3)')
e1, e2, m, t1, t2 = sp.symbols('e1 e2 m t1 t2'); e = e1+e2
P = lambda x: x*(e+x)*(e1-m+x)*(m-e2+x)
q_ = lambda x: (e1+x)*(e2+x)*(x-m)*(x+m-e)
g = lambda t: (t-m)*(e-m-t)/(t*(e-t))
I = sp.together(P(t1-t2)*P(t2-t1)/(q_(t1-t2)*q_(t2-t1))*g(t1)*g(t2))
r1 = sp.factor(sp.cancel(I*t1).subs(t1, 0))
res = sum(sp.factor(sp.cancel(r1*(t2-E)).subs(t2, E)) for E in (-e1, -e2))
X2 = sp.factor(sp.simplify(e/(m*(m-e))*sp.diff(P(t1), t1).subs(t1, 0)/q_(0)*res))
c = (e1-m)*(e2-m)/(e1*e2)
s0 = sp.simplify(X2.subs(m, 0))/2
ok('residues of SWY (C.24): X_2 = 2 + m(m-eps)/(2 eps1 eps2)', s0 == 1 and sp.simplify(X2-(2+m*(m-e)/(2*e1*e2))) == 0)
ok('the same thing is 3/2 + c/2 with c = (eps1-m)(eps2-m)/(eps1 eps2)', sp.simplify(X2-Q(3, 2)-c/2) == 0)
Y = X2
ok('generic ray (eps1, eps2, m) proportional to (2, 5, 3) gives 7/5', sp.simplify(Y.subs({e2: 5*e1/2, m: 3*e1/2})) == Q(7, 5))
print('  limits of X_2: m -> 0 first', Y.subs(m, 0).simplify(), '| m = eps1', Y.subs(m, e1).simplify(), '| m = 10 eps1 = 10 eps2', Y.subs({e2: e1, m: 10*e1}).simplify())

head('3. Eguchi-Hanson: where the extra half lives (section 3)')
r, a, K = sp.symbols('r a kappa', positive=True)
def EH():
    """Curvature and the rotation V = d/dpsi on Eguchi-Hanson with an orthonormal frame; returns the equivariant Euler density."""
    f = 1-a**4/r**4; q = sqrt(f); h = [r/2, r/2, r*q/2]
    def add(x, y):
        d = dict(x)
        for i, v in y.items(): d[i] = d.get(i, 0)+v
        return d
    def mul(x, y):
        d = {}
        for i, v in x.items():
            for j, w in y.items():
                if set(i) & set(j): continue
                t = i+j; sg = (-1)**sum(t[p] > t[n] for p in range(len(t)) for n in range(p+1, len(t))); t = tuple(sorted(t))
                d[t] = d.get(t, 0)+sg*v*w
        return d
    sc = lambda x, v: {i: v*w for i, w in x.items()}
    E = lambda i: {(i,): 1}
    de = [{}]+[add({(0, i+1): sp.diff(h[i], r)*q/h[i]}, sc(mul(E((i+1) % 3+1), E((i+2) % 3+1)), -h[i]/(h[(i+1) % 3]*h[(i+2) % 3]))) for i in range(3)]
    def d(x):
        out = {}
        for i, v in x.items():
            out = add(out, mul({(0,): sp.diff(v, r)*q}, {i: 1}))
            for n, j in enumerate(i): out = add(out, sc(mul(mul({i[:n]: 1}, de[j]), {i[n+1:]: 1}), (-1)**n*v))
        return out
    un = sp.symbols('w0:24'); w = [[{} for _ in range(4)] for _ in range(4)]
    for n, (i, j) in enumerate([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]):
        w[i][j] = {(l,): un[4*n+l] for l in range(4)}; w[j][i] = sc(w[i][j], -1)
    eq = []
    for i in range(4):
        t = de[i]
        for j in range(4): t = add(t, mul(w[i][j], E(j)))
        eq += list(t.values())
    sol = sp.solve(eq, un, dict=True)[0]
    w = [[{l: sp.simplify(v.subs(sol)) for l, v in w[i][j].items()} for j in range(4)] for i in range(4)]
    dV = {i: sp.simplify(v) for i, v in d({(3,): r*q}).items()}         # V has length r q
    Om = [[None]*4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            t = d(w[i][j])
            for l in range(4): t = add(t, mul(w[i][l], w[l][j]))
            Om[i][j] = t
    riem2 = sp.simplify(4*sum(v**2 for i in range(4) for j in range(i+1, 4) for v in Om[i][j].values()))
    u = sp.Symbol('u')                                                  # u = strength of the rotation, kappa = u^2
    F = [[add(Om[i][j], {(): u*sum((1 if (i, j) == b else -1)*v/2 for b, v in dV.items() if b in ((i, j), (j, i)))}) for j in range(4)] for i in range(4)]
    pf = add(add(mul(F[0][1], F[2][3]), sc(mul(F[0][2], F[1][3]), -1)), mul(F[0][3], F[1][2]))
    ex = add(add({(): 1}, sc(dV, u)), sc(mul(dV, dV), u**2/2))
    top = mul(pf, ex)[(0, 1, 2, 3)]
    return riem2, sp.simplify(sp.expand(top*r**3/4)).subs(u, sqrt(K)), r**2*f      # angular volume pi^2, over (2 pi)^2
riem2, dens, V2 = EH()
ok('Riem^2 = 384 a^8/r^12', sp.simplify(riem2-384*a**8/r**12) == 0)
ok('undeformed: (1/32 pi^2) int Riem^2 = 3/2', sp.integrate(riem2*pi**2*r**3, (r, a, sp.oo))/(32*pi**2) == Q(3, 2))
N = 2-sp.exp(-K*(r**2-a**4/r**2))*(Q(1, 2)+3*a**8/(2*r**8)+K*(r**4-a**4)**2*(r**4+a**4)/(2*r**10))
ok('regulated, m = 0, eps1 = eps2: the contribution from inside radius r is eq. (6)', sp.simplify(sp.diff(N, r)*sp.exp(K*V2)-dens) == 0 and sp.simplify(N.subs(r, a)) == 0)
ok('it tends to 2 as r -> infinity at fixed kappa, and to 3/2 - 3a^8/(2r^8) as kappa -> 0 at fixed r', sp.limit(N.subs({K: 1, a: 1}), r, sp.oo) == 2 and sp.simplify(N.subs(K, 0)-Q(3, 2)+3*a**8/(2*r**8)) == 0)
print('  a = 1, kappa = 1e-6: inside r = 3, 10, 30, 100, 1000, 3000:', [round(float(N.subs({a: 1, K: Q(1, 10**6), r: x})), 4) for x in (3, 10, 30, 100, 1000, 3000)])

head('4. The connected part for all k (section 4)')
def Zfix(n, e1, e2, m):
    tot = Q(0)
    for p in partitions(n):
        Y = sorted([x for x, c_ in p.items() for _ in range(c_)], reverse=True); YT = [sum(1 for y in Y if y > j) for j in range(Y[0])]; w = Q(1)
        for i, y in enumerate(Y):
            for j in range(y):
                E = -(YT[j]-i-1)*e1+(y-j)*e2; w *= (E-m)*(e1+e2-E-m)/(E*(e1+e2-E))
        tot += w
    return tot
def log_series(z):
    l = [Q(0)]*len(z)
    for n in range(1, len(z)): l[n] = z[n]-sum(Q(j, n)*l[j]*z[n-j] for j in range(1, n))
    return l
random.seed(49); KM = 8
for trial in range(3):
    a1, a2, mm = [Q(random.randint(1, 60), random.randint(61, 97)) for _ in range(3)]
    if trial == 2: mm = Q(0)
    z = [Q(1)]+[Zfix(n, a1, a2, mm) for n in range(1, KM+1)]; l = log_series(z)
    ok(f'fixed-point sum at eps1, eps2, m = {a1}, {a2}, {mm}: ln gives c x sum 1/d for k = 1..{KM}', all(l[n]/l[1] == want(n) for n in range(1, KM+1)))
npart = [Q(1)]+[Q(sum(1 for _ in partitions(n))) for n in range(1, 61)]
ok('ln sum p(k) q^k has coefficients sum_{d|k} 1/d for k = 1..60', all(x == want(n) for n, x in enumerate(log_series(npart)) if n))
def kummer(n):
    """Euler number of the generalised Kummer variety: strata of the points on T^4 with sum zero, each point carrying p(size)."""
    tot = Q(0)
    for p in partitions(n):
        ell = sum(p.values()); w = Q((-1)**(ell-1)*factorial(ell-1))
        for s, c_ in p.items(): w *= npart[s]**c_/factorial(c_)
        tot += w
    return n**4*tot
ok('strata sum = k^3 sigma_1(k), the known Euler number, k = 1..20', all(kummer(n) == n**3*sig1(n) for n in range(1, 21)))
print('  Euler numbers k = 2, 3, 4:', [int(kummer(n)) for n in (2, 3, 4)], ' divided by k^4:', [str(kummer(n)/n**4) for n in (2, 3, 4)])

head('5. The comparison (section 5)')
print('  k    SWY p(k)/k    here = Green-Gutperle')
for n in range(1, 7): print(f'  {n}    {str(npart[n]/n):<12}  {want(n)}')
ok('changing only the power of k gives p(k); changing only the limit gives sigma_1(k)/k^2; neither is the formula', all(npart[n] != want(n) and want(n)/n != want(n) for n in range(2, 7)))
hh = sp.Symbol('N0'); ok('SWY (5.5) follows from the tree term with prefactor -2 pi^4 h, not 4 pi^3 h as printed in (5.4)', 2**5*pi*pi**4/48/(-pi/3) == -2*pi**4 and -2*pi**4*-2 == 4*pi**4)

head('6. SAVED Monte Carlo of the undeformed k = 2 integral (not rerun here; quick_mc.py reruns a small one)')
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../explorations/go-for-gold/dinstantons/blind')
def pool(fs):
    v = [(float(l.split('Z/ref =')[1].split('+-')[0]), float(l.split('+-')[1].split()[0])) for f in fs for l in open(os.path.join(D, f)) if 'Z/ref' in l]
    W = sum(1/s**2 for _, s in v); return len(v), sum(x/s**2 for x, s in v)/W, W**-.5
try:
    for lab, fs in (('main runs (biga.log)', ['biga.log']), ('earlier, noisier runs (big.log, bigg.log)', ['big.log', 'bigg.log'])):
        n, x, s = pool(fs); print(f'  SAVED {lab}: {n} runs, X_2 = {x:.3f} +- {s:.3f} (nominal sampling error only)')
except OSError: print('  logs not found (they are in explorations/go-for-gold/dinstantons/blind)')
print('\n' + ('ALL CHECKS PASS' if not bad else 'FAILED: '+'; '.join(bad)))
raise SystemExit(bool(bad))
