"""D360. Two ways to count area powers, plus the reducible KK threshold."""
from fractions import Fraction as F
from itertools import product

from math import ceil, fsum, pi

import mpmath as mp
from scipy.special import k1
import sympy as s


def check_graph(brane, bulk, d=0):
    # Each brane vertex lists (worldvolume valence, bulk valence).
    # Bulk vertices list their total valence. Four external open fields.
    n_open, n_bulk = map(sum, zip(*brane))
    Iw, Ib = F(n_open-4, 2), F(n_bulk+sum(bulk), 2)
    Vw, Vb = len(brane), len(bulk)
    L, D = Iw + Ib - Vw - Vb + 1, Ib - Vb
    assert min(Iw, Ib, L, D) >= 0 and Iw.denominator == Ib.denominator == 1
    # Expand brane tension and bulk Einstein action in canonical fields.
    delta = sum(3*n-6+F(9*h, 2) for n,h in brane)
    delta += sum(F(9*(h-2), 2) for h in bulk) + d
    assert delta == 6*(L+1) + 3*D + d
    # Instead count bosonic momenta, explicitly normalising every torus mode.
    A_kk = sum(1-F(n+h, 2) for n,h in brane) + sum(1-F(h, 2) for h in bulk)
    momenta = 4*L + 5*D + n_open + 2*Vb + d - 2*(Iw+Ib)
    A_8 = A_kk - (momenta-8)/2
    assert A_kk == -1-L and A_8 == 4-delta/2
    power = A_8 + delta/6
    assert power == 4-delta/3
    if L >= 1:
        assert power <= 0
        assert (power == 0) == (L == 1 and Ib == Vb == d == 0)
    return L, D, power


# Include one-point bulk source and both pure and mixed brane interactions.
assert check_graph([(4,0)]*2, []) == (1, 0, 0)
assert check_graph([(2,1)]*2, []) == (0, 1, 1)
assert check_graph([(0,1),(6,1)], []) == (1, 1, -1)
assert check_graph([(0,1),(2,1),(2,1)], [3]) == (0, 2, 0)
assert check_graph([(2,1),(2,1)], [3,3]) == (1, 2, -2)
for pattern in ((8,), (6,4), (4,4,4)):
    assert check_graph([(n,0) for n in pattern], []) == (2, 0, -2)
# Necessary incidence tests, not an enumeration of inequivalent graphs.
n = 0
for Vw,Vb,Iw,Ib,d in product(range(1,5),range(5),range(7),range(9),[0,1,4,6]):
    if Iw+Ib < Vw+Vb-1 or 2*Ib < 3*Vb+(Ib>0):
        continue
    slots = [0]*Vw
    for j in range(2*Ib-3*Vb):
        slots[j%Vw] += 1
    brane = [(len(range(i,4+2*Iw,Vw)), slots[i]) for i in range(Vw)]
    check_graph(brane,[3]*Vb,d)
    n += 1
print('power-count identities on', n, 'incidence lists')

A,l,z,R = s.symbols('A l z R',positive=True)
T2, T5 = 1/((2*s.pi)**2*l**3), 1/((2*s.pi)**5*l**6)
k11sq, k10sq = (2*s.pi)**8*l**9/2, s.pi/(A*T5)**2
assert s.simplify(k11sq/A-k10sq*A*T2/(2*s.pi)) == 0
for dim, expected in [(5,-3*z**(-s.Rational(3,2))/(8*24*s.pi**2)),
                      (6,-1/(64*s.pi**3*z))]:
    # d^3/dz^3 of the propagator integrated in dim dimensions, UV finite
    val = -s.gamma(4-s.Rational(dim,2)) * z**(s.Rational(dim,2)-4)/(4*s.pi)**s.Rational(dim,2)
    assert s.simplify(val-expected) == 0
assert s.diff(-z**2*s.log(z)/(128*s.pi**3),z,3) == -1/(64*s.pi**3*z)

# Direct convergent sum vs Poisson integration of the Gaussian, t = R sqrt(z).
mp.mp.dps = 40
for t in map(mp.mpf, ('0.05','0.2','1','5')):
    J = (1+2*mp.nsum(lambda k:(1+(k/t)**2)**(-mp.mpf('1.5')), [1,mp.inf]))/(2*t)
    h = 2*pi*float(t)
    dual = 1+fsum(2*h*n*k1(h*n) for n in range(1,ceil(60/h)+1))
    assert abs(J-dual) < mp.mpf('3e-14')
    assert abs(J-1) <= 1/(2*t)
    assert abs(J-1/(2*t)-mp.zeta(3)*t*t) <= mp.mpf('1.5')*mp.zeta(5)*t**4
    print('R sqrt(z) =', t, 'J =', mp.nstr(J,17))
