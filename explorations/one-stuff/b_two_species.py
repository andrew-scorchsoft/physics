"""Two kinds of matter on two metrics: what the data say (D263, route B).

Linear Fierz-Pauli limit. Two metrics with strengths M1^2, M2^2, one massless
and one massive (range L) spin-2 mode. Static pull relative to the long-range one:
   like kinds  1-1:  1 + (4/3)(M2^2/M1^2) Y ,   unlike kinds 1-2:  1 - (4/3) Y
(known: Berezhiani, Nesti, Pilo, Rossi arXiv:0902.0144). Part A rechecks this.
Part B turns published limits into limits on L that hold for ANY strength ratio.
"""
import numpy as np, sympy as sp
from scipy.optimize import brentq
from scipy.special import k1

print("PART A: solve the two coupled linear systems directly")
# de Donder-like static exchange: massless amplitude  T.T - T T/2, massive T.T - T T/3
M1, M2, Y = sp.symbols('M1 M2 Y', positive=True)
K = sp.diag(M1**2, M2**2); m2 = sp.Matrix([[1, -1], [-1, 1]])*M1**2*M2**2/(M1**2+M2**2)
# propagator of (K k^2 + m2 mu^2): residues at the two poles
k2, mu = sp.symbols('k2 mu', positive=True)
prop = sp.simplify((K*k2+m2*mu).inv())
res0 = (prop*k2).applyfunc(sp.simplify).subs(k2, 0); resm = ((prop-res0/k2)*(k2+mu)).applyfunc(sp.simplify)
for name, light in (("matter", 0), ("light", 1)):
    # source T00=1; probe T00 for matter, trace-free for light (T00=1, Tii=1)
    f0, fm = (sp.Rational(1, 2), sp.Rational(2, 3)) if not light else (1, 1)
    for i, j in ((0, 0), (0, 1)):
        print("   %s of kind %d near kind %d: 1 + (%s) Y" % (name, i+1, j+1, sp.factor(sp.simplify(resm[i, j]*fm/(res0[i, j]*f0)))))

print("PART B: limits on the range L, whatever M1/M2")
Rs = 6.957e8; b = 1.6*Rs
allowed = (2*2.3-2.1)*1e-5/2                       # (1+g)/2 low by at most this, 2 sigma, Cassini via Will 1403.7377
x = brentq(lambda x: x*k1(x)-allowed, 1, 40)
print("   light on metric 2, Sun on metric 1 (point Sun): m b > %.1f, L < %.2g km" % (x, b/x/1e3))
me = 5.48580e-4
eps = lambda Z, A: Z*me/A
# MICROSCOPE final: eta(Ti,Pt) = (-1.5 +- 2.3 +- 1.5)e-15 (2209.15487)
d = eps(22, 47.867)-eps(78, 195.084)
Ymax = (1.5+2*np.hypot(2.3, 1.5))*1e-15/(4/3*d)
lam = np.logspace(1, 8, 8); IE = np.array([3.94e-7, 4.31e-6, 4.69e-5, 9.81e-4, 1.36e-2, 1.72e-1, 8.77e-1, 9.98e-1]) # Table IX, 2405.10982
R, h = 6.371e6, 7.1e5
def YE(L):
    q = np.exp(np.interp(np.log(L), np.log(lam), np.log(IE)))
    return q*(1+(R+h)/L)*np.exp(-h/L)/(1+R/L)
L = brentq(lambda L: YE(L)-Ymax, 1e4, 1e7)
print("   electrons on metric 2, MICROSCOPE: electron share differs by %.2e, Y < %.1e, L < %.0f km" % (d, Ymax, L/1e3))
# Eot-Wash 3 t uranium: a_Cu - a_Pb = (1.0 +- 2.8)e-13 cm/s^2 against 9.2e-5 cm/s^2
lamA = np.array([.010, .014, .020, .028, .05, .07, .10, .20, .50, 1.0])
IA = np.array([1.23e-8, 1.75e-7, 1.53e-6, 7.46e-6, 5.45e-5, 1.25e-4, 2.47e-4, 5.61e-4, 8.44e-4, 9.19e-4])/9.49e-4  # Table X
coul = lambda Z, A: 0.711*Z*(Z-1)/A**(1/3)/(A*931.494)
for what, dd in (("electrons", eps(29, 63.546)-eps(82, 207.2)), ("electric energy of nuclei (rough)", coul(29, 63.546)-coul(82, 207.2))):
    lim = ((5.6-1.0) if dd > 0 else (5.6+1.0))*1e-13/9.2e-5/(4/3*abs(dd))
    L = np.exp(np.interp(np.log(lim), np.log(IA), np.log(lamA)))
    print("   %s on metric 2, uranium attractor: share differs by %.2e, Y < %.1e, L < %.1f cm%s, mass > %.1e eV" % (what, dd, lim, L*100, " (edge of table)" if L <= .0100001 else "", 1.97327e-7/L))
