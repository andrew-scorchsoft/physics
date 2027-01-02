#!/usr/bin/env python3
"""Bosonised evaluator against the exact literal master; SL(2); geometry and D531 normalisation."""
import sys, os, random
import numpy as np
from fractions import Fraction as Fr
import master as m; from master import *
import lower_kv as K
m.KM = -1
random.seed(7)
def exact(z, y, x, u, l, a, p, wq, vt):
    Bt = {'dc0': vt['dd'], 'l': vt['l'], 'z': vt['z'], 'y': vt['y'], 'x': vt['x']}; Bq = {'z': wq[0], 'y': wq[1]}
    full = expect([Bt, Bq], [pco(p, 'p', 1), D(), Yst(l, 'l'), pco(a, 'a', 0), Xi(u, y), V(z), Yst(y, 'y'), W(x), mu()]).body()
    # which branches contribute?
    only = expect([Bt, Bq], [pco(p, 'p', 1, (2,)), D(), Yst(l, 'l'), pco(a, 'a', 0, (2,)), Xi(u, y), V(z), Yst(y, 'y'), W(x), mu()]).body()
    # literal source: Xi [z' J c Y_d c O + y' cJ Y_d c O] with B_t only
    lit = sum((wq[i]*expect([Bt], [pco(p, 'p', 1, (2,)), D(), Yst(l, 'l'), pco(a, 'a', 0, (2,)), Xi(u, y)]+s+[mu()]).body()
               for i, s in enumerate(([JJ(z), Yst(y, 'y'), W(x)], [V(z), one(('dxi', y), ('e', -2, y)), W(x)]))), Fr(0))
    assert full == only == lit
    return full
rat = []
for _ in range(5):
    v = [Fr(q*5+1, 11) for q in random.sample(range(-40, 40), 7)]; w = [Fr(random.randint(-50, 50), 7) for _ in range(7)]
    vt = dict(dd=w[2], l=w[3], z=w[4], y=w[5], x=w[6])
    e = exact(*v, w[:2], vt); f = K.kernel(*[np.float64(float(q)) for q in v], [float(q) for q in w[:2]], {k: float(q) for k, q in vt.items()})
    rat.append(float(f)/float(e))
seq = 'Bt eP bP c0 dc0 e0 cl xl eA bA Xi Bq cz J cy xy cx O cr M'.split(); dst = 'Bt Bq bP bA c0 dc0 cl cz cy cx cr eP e0 eA xl Xi xy J O M'.split()
ix = [dst.index(k) for k in seq]; inv = sum(ix[i] > ix[j] for i in range(20) for j in range(i+1, 20)); print('inversions', inv, '-> SIGN', (-1)**inv*(-1)**3, 'x bc ordering')
print('fast/exact literal:', rat); assert max(abs(r-rat[0]) for r in rat) < 1e-9 and abs(rat[0]-1) < 1e-9
print('PROVED (exact, by phi charge): only (X+2,X+2) contributes; c dxi, matter and lower xi-fibre branches vanish')
# lower join: X(p)-X(p') -> xi(p)-xi(p'), any branch of X(a), B_q only (one-form) : zero by phi charge -6+2
j = expect([{'z': Fr(2), 'y': Fr(-3)}], [one(('Xi', Fr(7), Fr(9))), D(), Yst(Fr(5), 'l'), pco(Fr(-4), 'a', 0), Xi(Fr(1, 2), Fr(1, 3)), V(Fr(3)), Yst(Fr(1, 3), 'y'), W(Fr(-2)), mu()])
assert not any(j.v.values()); print('lower xi-joins on K_v vanish: PASS')
# SL(2): finite mu, D at a general point, random complex Moebius map
rng = np.random.default_rng(3); cplx = lambda n: rng.normal(size=n)+1j*rng.normal(size=n)
for _ in range(4):
    P = cplx(9); g = cplx(4); (A, B, C, E) = g; det = A*E-B*C
    f = lambda s: (A*s+B)/(C*s+E); df = lambda s: det/(C*s+E)**2; h = lambda s: -2*C/(C*s+E)   # f''/f'
    z, y, x, u, l, a, p, d, r = P; w = cplx(2); v = dict(zip(['d', 'dd', 'l', 'z', 'y', 'x', 'r'], cplx(7)))
    loc = dict(d=d, l=l, z=z, y=y, x=x, r=r)
    v2 = {k: df(loc[k])*v[k] for k in loc}; v2['dd'] = v['dd']+h(d)*v['d']
    o = K.kernel(z, y, x, u, l, a, p, w, v, r, d)
    n = K.kernel(f(z), f(y), f(x), f(u), f(l), f(a), f(p), [w[0]*df(z), w[1]*df(y)], v2, f(r), f(d))
    print('SL2', o, abs(n/o-1)); assert abs(n/o-1) < 1e-8
    # global projective vector in the B_t row annihilates the form
    e = cplx(3); vec = lambda s: e[0]+e[1]*s+e[2]*s*s
    v3 = {k: v[k]+vec(loc[k]) for k in loc}; v3['dd'] = v['dd']+e[1]+2*e[2]*d
    assert abs(K.kernel(z, y, x, u, l, a, p, w, v3, r, d)/o-1) < 1e-8
# mu -> infinity
P = cplx(7); w = cplx(2); v = dict(zip(['dd', 'l', 'z', 'y', 'x'], cplx(5)))
o = K.kernel(*P, w, v); n = K.kernel(*P, w, dict(v, r=0), 1e7, 0)
print('mu->inf', abs(n/o-1)); assert abs(n/o-1) < 1e-5
# geometry against D531 and D531 (1) through the literal master at true chart points
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../d531')); sys.dont_write_bytecode = True
import check_raised_lower as C31
for part, t, ph in (('L', .01, 1), ('C', .37, 2), ('R', .013, .4+.3j)):
    for word in (1, 2):
        ga, a, aD, yy, pp = C31.geom(3, K.RD(t), part, word, ph)
        g, pf = K.germs(part, K.RD(t), 3); gD, gY = (g[0], g[1]) if word == 1 else (g[1], g[0])
        d, dd = K.act(gD, 0); Y, dY = K.act(gY, 0); a0, da = K.act(g[2], 0)
        w = ph
        if part == 'R': w = ph*(1+36*K.RD(t))/2; 
        pv = pf(w)
        for s, q in ((Y-d, yy.v), (dY-dd, yy.d), (a0-d, a.v), (da-dd, a.d), (K.dlogrho(gD), aD.d/aD.v), (pv-d, pp.v)): assert abs(s-q) < 1e-13
        for ws in (.2+.1j, -.3): assert abs(K.act(g[2], ws)[0]-d-C31.val(ga, ws).v) < 1e-13
print('independent geometry (values and t-derivatives) = D531 geom(): PASS')
# ---- same literal functional on both states at true chart points, both words -------------------
def chart(word, part, t, al=3):
    g, pf = K.germs(part, t, al); gD, gY = (g[0], g[1]) if word == 1 else (g[1], g[0]); gA = g[2]; d, dd = K.act(gD, 0)
    at = lambda G, w: [complex(v) for v in (K.act(G, w)[0]-d, K.act(G, w)[1]-dd)]
    (ga, gb), (gc, ge) = gA[0]; J = lambda w: complex((ga*ge-gb*gc)/(gc*w+ge)**2)
    return at, gA, gY, J, complex(K.dlogrho(gD)), pf, d
for part, t, ph in (('L', .01, 1), ('C', .37, 2), ('R', .013, .4+.3j)):
    for word in (1, 2):
        t = K.RD(t); at, gA, gY, J, dD, pf, d = chart(word, part, t)
        y, dy = at(gY, 0); a, da = at(gA, 0); zz, xx = .31+.22j, -.1; z = at(gA, zz)[0]; x = at(gA, xx)[0]
        p, dp = complex(C31.geom(3, t, part, word, ph)[4].v), complex(C31.geom(3, t, part, word, ph)[4].d)
        lit = expect([{'dc0': dD, 'l': dy, 'a': da, 'p': dp}], [pco(p, 'p', 1), D(), Yst(y, 'l'), pco(a, 'a', 0), JJ(z), OO(x), mu()]).body()*J(zz)*J(xx)
        ref = complex(C31.one(3, t, zz, xx, part, word, ph)); print('X0 K: literal master / D531 one()', part, word, lit/ref); assert abs(lit/ref-1) < 1e-9
        if part == 'R': continue
        z1, y1, zq, yq, x1, u1 = K.upper(1, 1, K.RD(.6), 3, 1/6); acc = 0
        for k in range(3 if part == 'L' else 4):
            for w in .5*np.exp(2j*np.pi*(np.arange(8)+.21)/8):
                Z, Y, X = at(gA, z1), at(gA, y1), at(gA, x1)
                acc += expect([{'dc0': dD, 'l': dy, 'z': Z[1], 'y': Y[1], 'x': X[1]}, {'z': complex(zq)*J(z1), 'y': complex(yq)*J(y1)}],
                              [pco(complex(pf(k)-d), 'p', 1), D(), Yst(y, 'l'), pco(at(gA, w)[0], 'a', 0), Xi(at(gA, u1)[0], Y[0]), V(Z[0]), Yst(Y[0], 'y'), W(X[0]), mu()]).body()/8/(3 if part == 'L' else 4)
        ref = complex(K.density(word, part, t, 1, 1, K.RD(.6), 3, 1/6, Na=8)); print('X0 K_v: literal master / density()', part, word, acc/ref); assert abs(acc/ref-1) < 1e-8
# ---- retained NS coefficient: pole() against literal parent <c eta X0 K_v mu> and against r*density
P = K.pole(3, 1/6); q, w = K.gauss(0, 1, 14); tot = {}
for wd in (1, 2):
    for r in (1e-6, 1e-7):
        S = complex(r*sum(s*mm*np.sum(w*K.density(wd, 'L', K.RD(r), s, mm, q, 3, 1/6)) for s, mm in K.PIECES)); print('r*density', wd, r, S)
        assert abs(S-complex(sum(P.values()))) < 2e-7*r*1e3+1e-13
z1, y1, zq, yq, x1, u1 = K.upper(1, 1, K.RD(.6), 3, 1/6); f = lambda s: complex(1+s/(3*(1-s/6))); J = lambda s: complex(1/(3*(1-s/6)**2)); acc = 0
# literal -1/4 <c eta X0 Xi B_q V Y W mu>; moving B_q to the far left crosses c, eta, Xi: -> +1/4
for a in .5*np.exp(2j*np.pi*(np.arange(32)+.21)/32):
    acc += .25*expect([{'z': complex(zq)*J(z1), 'y': complex(yq)*J(y1)}], [one(('c', 0., 'n'), ('eta', 0.)), pco(f(a), 'a', 0), Xi(f(u1), f(y1)), V(f(z1)), Yst(f(y1), 'y'), W(f(x1)), mu()]).body()/32
d7 = complex(K.RD(1e-8)*K.density(1, 'L', K.RD(1e-8), 1, 1, K.RD(.6), 3, 1/6)); print('parent -1/4<c eta X0 K_v mu>', acc, 'r*density', d7); assert abs(acc/d7-1) < 1e-6
# pure daughter [D,Y_l,node]: the residue does not depend on where the single ordinary PCO sits
t = K.RD(1e-7); at, gA, gY, J7, dD, pf, d = chart(1, 'L', t); y, dy = at(gY, 0); Z, Y, X = at(gA, z1), at(gA, y1), at(gA, x1)
R = [1e-7*expect([{'dc0': dD, 'l': dy, 'z': Z[1], 'y': Y[1], 'x': X[1]}, {'z': complex(zq)*J7(z1), 'y': complex(yq)*J7(y1)}],
     [pco(y*s, 'p', 1), D(), Yst(y, 'l'), pco(at(gA, .5)[0], 'a', 0), Xi(at(gA, u1)[0], Y[0]), V(Z[0]), Yst(Y[0], 'y'), W(X[0]), mu()]).body() for s in (1.001, 1.5, -2., .3+1j)]
print('residue for four daughter PCO positions', R); assert max(abs(v/R[0]-1) for v in R) < 1e-4
