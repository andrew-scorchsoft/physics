#!/usr/bin/env python3
"""Exact rational fixtures: D531 eq (1); closure; transgression linking K_v to K."""
import random, itertools
from fractions import Fraction as Fr
import master as m
from master import *
random.seed(535)
def rnd(): return Fr(random.randint(-400, 400), random.randint(7, 60))
# --- 1. D531 (1) from the same literal formula -------------------------------------------------
def d531(z, x, a, p, y, dy, dD, da, dp):
    A = N.c(a) + eps(0, 2); P0 = N.c(p) + eps(0, 2)
    def G(a, p, dp):
        A = N.c(a) + eps(0, 2); a1 = N.c(a) + eps(0)
        # Schiffer entries held fixed in the split derivative
        C = p*p*dy/(a1*a1*(a1-p)) + y*p*(y-p)*dD/(a1*(a1-y)*(a1-p)) - y*y*dp/(a1*a1*(a1-y))
        E = 1/(y*y*(A-p)**2) - 1/(p*p*(A-y)**2)
        P = (a1-x)**2*(a1-z)*(a1-y)**4
        return -(C*E*P).v.get(1, 0)/4
    Mm = (dy-y*dD)*(a-y)**2*(p-y)**2/(4*y*y*(a-p)**4)*(4*((p-z)+(a-z))*(a-x)*(p-x)+(p-z)*(a-x)**2+(a-z)*(p-x)**2)
    return -(G(a, p, dp)+G(p, a, da)-Mm)/((x-z)*(x-y)**2*(z-y)), Mm
def LK(z, x, a, p, y, dy, dD, da, dp, br=(2, 1, 0)):
    """L4 integrand of X(a) J(z)O(x): literal <B_t X(p) D Y_l X(a) J O mu>"""
    Bt = {'dc0': dD, 'l': dy, 'a': da, 'p': dp}
    return expect([Bt], [pco(p, 'p', 1, br), D(), Yst(y, 'l'), pco(a, 'a', 0, br), JJ(z), OO(x), mu()]).body()
sig = set()
for km in (1, -1):
    m.KM = km; ok = []
    for _ in range(4):
        v = [rnd() for _ in range(9)]
        ok.append(LK(*v)/d531(*v)[0])
    print('KM', km, 'literal/D531(1):', ok if len(set(ok)) < 3 else 'not constant')
    if len(set(ok)) == 1: sig.add((km, ok[0]))
assert len(sig) == 1
KM0, SIGMA = sig.pop(); m.KM = KM0
print('EXACT TEST (rational identity at random points): literal master = SIGMA * D531(1), SIGMA =', SIGMA, ', matter sign KM =', KM0)
# --- 2. closure ---------------------------------------------------------------------------------
names = ['z', 'y', 'x', 'u', 'l', 'dc0', 'a', 'p']
B = {k: {k: Fr(1)} for k in names}
# a_D enters only through its log velocity; the correlator itself does not depend on it.
def Om(kind, comp, th):
    Bs = [B[k] for k in comp]; z, y, x, u, l, a, p = [th[k] for k in ('z', 'y', 'x', 'u', 'l', 'a', 'p')]
    pre = [pco(p, 'p', 1), D(), Yst(l, 'l'), pco(a, 'a', 0)]
    if kind == 'Xi': mid = [Xi(u, y), V(z), Yst(y, 'y'), W(x)]
    elif kind == 'Xu': mid = [pco(u, 'u', 3), V(z), Yst(y, 'y'), W(x)]
    elif kind == 'VW': mid = [V(z), W(x)]
    return expect(Bs, pre+mid+[mu()])
def dOm(kind, comp, th):
    """component comp of d Omega = sum_k (-1)^k d_{k} Omega_{comp minus k}"""
    tot = Fr(0)
    for i, k in enumerate(comp):
        if k == 'dc0': continue
        t2 = dict(th); t2[k] = N.c(th[k])+eps(2)
        w = Om(kind, comp[:i]+comp[i+1:], t2)
        tot += (-1)**i*w.v.get(4, 0)
    return tot
def pt():
    v = random.sample(range(-60, 60), 7)
    return {k: Fr(q*7+1, 13) for k, q in zip(('z', 'y', 'x', 'u', 'l', 'a', 'p'), v)}
import time; t0 = time.time(); n = 0
for _ in range(2):
    th = pt()
    for comp in itertools.combinations(['z', 'x', 'l', 'dc0', 'a', 'p'], 4):
        assert dOm('VW', list(comp), th) == 0; n += 1
print('EXACT TEST at random rational points: d Omega[V W]=0,', n, 'components (X+2, c dxi and matter branches mixed)', time.time()-t0)
n = 0; kap = set(); nz = 0
for _ in range(1):
    th = pt()
    for comp in itertools.combinations(names, 3):
        if 'u' in comp and 'dc0' in comp and 'a' in comp: pass
        L = dOm('Xi', list(comp), th)
        comp2 = [c for c in comp]
        R1 = Om('Xu', comp2, th).body(); R2 = Om('VW', comp2, th).body() if not ({'u', 'y'} & set(comp2)) else 0
        # X(y)Y(y) = 1/4 : the attached image has no y dependence and no dy component
        R = R1 - Fr(1, 4)*R2
        n += 1
        if R: kap.add(L/R); nz += 1
        else: assert L == 0
print('d Omega[Xi V Y W] = KAPPA*(Omega[X(u) V Y W] - 1/4 Omega[V W]) in', n, 'components,', nz, 'nonzero; KAPPA =', kap, time.time()-t0)
assert kap == {Fr(-1)}
# wrong relative normalisation must fail
th = pt(); c = ['z', 'x', 'l']
L = dOm('Xi', c, th); assert L != -(Om('Xu', c, th).body()+Fr(1, 4)*Om('VW', c, th).body())
# --- 3. X(s)Y(y) -> 1/4 limit inside the full correlator, exactly (via Richardson on rationals)
th = pt(); c = ['z', 'x', 'l']; prev = None
for k in (4, 8, 12):
    t2 = dict(th); t2['u'] = th['y']+Fr(1, 10**k)
    r = Om('Xu', c, t2).body()/Om('VW', c, th).body(); print('X(s->y)Y(y) ratio', float(r))
assert abs(r-Fr(1, 4)) < Fr(1, 10**10)
