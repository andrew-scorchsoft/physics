"""Checks every PROVED claim in the README in exact fractions, then two numerical ones. Takes about ten seconds.
Usage: python verify.py"""
from fractions import Fraction as F
import numpy as np
from exact import M, V4
import benchmarks, lrmodel
n = 0
def check(name, ok):
    global n; n += 1; print(('ok    ' if ok else 'FAIL  ') + name); assert ok
O = M((0, 0), (0, 0))

print('1. arXiv:2612.12540v1. Its potential has -lambda4 and -alpha2 where ours has a plus sign, so l4 = +1 here')
bp = dict(l1='0.124', l2='0.75', l3='0.4', l4=1, r1='0.000017', r2='0.75', a1='0.00041', a2='-0.0075', a3=4)
P = M((7, 0), (0, -2)); v = V4(bp, P, O, O)
check(f'printed benchmark: P = diag(7,-2), no triplet, V4 = {v} < 0', v == F(-282521, 250))
# every scanned point: V4 rises with l1, l2, l3 and falls with |l4| along this direction, so the worst corner covers the scan
cor = V4(dict(l1='0.13', l2='0.8', l3='0.5', l4='0.9'), P, O, O)
check(f'whole scan range (Table 2): least favourable corner still gives V4 = {cor} = {float(cor/2809):.4f} per (Tr P^t P)^2', cor < 0)
x, z = F(53), F(-28)
check('  and V4 = l1 x^2 + (2 l2 + l3) z^2 + 2 l4 x z with x = 53, z = -28, so that corner is the least favourable', cor == F('0.13')*x*x + (2*F('0.8') + F('0.5'))*z*z + 2*F('0.9')*x*z)
check('lowest bidoublet value l1 - l4^2/(2 l2 + l3) = -1911/4750', F('0.124') - 1/(2*F('0.75') + F('0.4')) == F(-1911, 4750))

import sympy as sp
# the printed potential for the bidoublet diag(k1, k2)/sqrt 2 and Delta0 = vR/sqrt 2, and its masses at the benchmark
k1, k2, w = sp.symbols('k1 k2 w', real=True); S = {k: sp.Rational(str(q)) for k, q in dict(l1='0.124', l2='0.75', l3='0.4', l4=-1, r1='0.000017', a1='0.00041', a2='0.0075', a3=4).items()}
xx, zz, BB = (k1**2 + k2**2)/2, k1*k2, w**2/2
U4 = S['l1']*xx**2 + (2*S['l2'] + S['l3'])*zz**2 - 2*S['l4']*xx*zz + S['r1']*BB**2 + S['a1']*xx*BB - 2*S['a2']*zz*BB + S['a3']*BB*k2**2/2
kp, tb, vR = .246, 1.6e-4, 17.; at = {k1: kp/np.sqrt(1 + tb*tb), k2: tb*kp/np.sqrt(1 + tb*tb), w: vR}
m = sp.symbols('m1:4'); U = U4 - m[0]*xx - 2*m[1]*zz - m[2]*BB; X = (k1, k2, w)
mu = sp.solve([sp.diff(U, q).subs(at) for q in X], m); H = np.array(sp.hessian(U, X).subs(mu).subs(at), dtype=float)
ms = 1000*np.sqrt(np.linalg.eigvalsh(H)); print('  tree masses from the printed inputs, GeV:', np.round(ms, 1))
check('  they are the light Higgs pair the paper wants (95 and 125 GeV, to 2%) and a heavy state, so the couplings are read correctly', abs(ms[0]/95.4 - 1) < .02 and abs(ms[1]/125.1 - 1) < .02 and ms[2] > 2e4)
print('2. arXiv:2501.14669v2, Appendix D, two doublets h and H at right angles, so the l4 to l7 terms vanish')
l1, l2, l3 = F('0.0078'), F('0.3'), F('-0.3')
check('|h|^2 = 2, |H|^2 = 1: V4 = -168/625', 4*l1 + l2 + 2*l3 == F(-168, 625))
check("the paper's own test l1 + 2 l2 + l3 > 0 passes", l1 + 2*l2 + l3 > 0)
check('the exact test l3 > -2 sqrt(l1 l2) fails, since l3^2 > 4 l1 l2 with l3 < 0', l3*l3 > 4*l1*l2)

print('3. arXiv:1907.07153v2, the plotted (alpha3, lambda1) plane')
B = dict(l1=1, l2='1/2', l3=3, l4='-1/2', r1=1, r2='1/2', r3=3, r4='-1/2', a1='1/2')
for a3, lam, p, t in (('-4', '31/10', F(1, 18), F(4, 3)), ('-37/10', '13/5', F(1, 18), F(5, 4))):
    c = dict(B, l1=lam, a3=a3); v = V4(c, M((p, 0), (0, 1)), O, M((0, 0), (t, 0)))
    check(f'alpha3 = {a3}, lambda1 = {lam}: P = diag({p},1), right triplet entry {t}, V4 = {v} < 0', v < 0)
    # the list there: with 2 l2 + l3 = 4 > 1/2 = |l4| the binding lines are alpha1 + alpha3 + 2 sqrt(l1) and the +- line
    A3, L = F(a3), F(lam); m = lambda q, f: q >= 0 or 4*f > q*q
    f2 = L - F(1, 16); f4 = L + 3 - 1 - F(1, 8); f3 = L + 3 + 2*(F(1, 2) - F(1, 2))
    s_hi = F(99217, 100000)                                   # above sqrt(63/64), and alpha3 < 0, so using it is the harder test
    assert s_hi**2 > F(63, 64)
    g = (1, F(3, 2), F(5, 4), F(5, 4))                        # r1, r1+r2, (r3+2r1)/4, (r3-2|r4|+2(r1+r2))/4
    ok = min(L, f2, f3, f4) > 0 and all(m(F(1, 2) + A3, L*k) and m(F(1, 2) + A3/2, L*k) and m(F(1, 2) + A3/2*(1 + s_hi), f2*k)
         and m(F(1, 2) + A3/2, min(f2, f3, f4)*k) for k in g)
    check('  every line of the published list holds, in exact arithmetic', ok)
    check('  and the coded list agrees', lrmodel.published_list({k: float(F(str(q))) for k, q in c.items()}))

import shortrule
print('4. The short four-line rule does not promise a floor')
c = shortrule.point(); v = V4(c, M((1, 0), (0, -1)), O, O)
check(f'2506.09319: a point inside every limit on the quartic couplings, (5.5)-(5.9) and (5.11), with V4 = {v} < 0 at diag(1,-1)', shortrule.limits(c) and v < 0)
c, cs = shortrule.point2312(); v = V4(c, M((1, 0), (0, 1)), O, O)
check(f'2312.11045: a point of the box in eq. (54) with 0 < l1 and V4 = {float(v):.3f} < 0 at diag(1,1)', 0 < c['l1'] < 4 and v < 0)
import modelfile
v = modelfile.value(); check(f'1401.3345: printed settings, P = diag(1, i), V4 = {v} < 0', v == -modelfile.sp.Rational(258, 125))
print('5. Theorem A applied to printed benchmarks')
for k, c in benchmarks.B.items(): check(f'stable by a written argument: {k}', benchmarks.proof(c))

print('6. Numerical, not exact')
for k, c in lrmodel.PLANTED.items(): check(f'planted failure found: {k}', lrmodel.published_list(c) and lrmodel.lowest(c)[0] < 0 and lrmodel.reduced(c, 61) < 0)
import running
a, s = running.run(.935); w = []
for L in np.linspace(10, 18, 81):
    y = s.sol(L*np.log(10))[4:]; w.append((y[0] + 2*y[1] + y[2], y[2] + min(y[3], 0) + 2*np.sqrt(max(y[0], 0)*y[1])))
w = np.array(w); check('2501.14669, one-loop running from 1e10 to 1e18 GeV: its test passes and the exact one fails at every step', w[:, 0].min() > 0 and w[:, 1].max() < 0)
a, s = running.run(.935, l=(7.8e-3, .3, .3, 0.)); w = np.array([s.sol(L*np.log(10))[4:] for L in np.linspace(10, 18, 81)])
print(f'  with +0.30 in place of -0.30: smallest l1 on the way up {w[:, 0].min():.4f}, smallest l3 {w[:, 2].min():.3f}, smallest l2 {w[:, 1].min():.3f}, largest coupling {w.max():.2f}')
print(f'{n} checks passed')
