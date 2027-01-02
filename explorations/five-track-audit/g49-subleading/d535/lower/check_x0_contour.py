#!/usr/bin/env python3
"""X0 on a state containing Xi=xi(u)-xi(y) is a circle around u, NOT the centre value X(f_A(0)).
(1) exact OPE double pole of X(a) with xi(u); regularity at z,y,x.  (2) effect on D531 section 6 contact."""
import random
import numpy as np
from fractions import Fraction as Fr
import master as m; from master import *
import lower_kv as K
m.KM = -1; random.seed(11)
v = dict(zip('zyxulp', [Fr(3, 2), Fr(-5, 7), Fr(9, 4), Fr(1, 3), Fr(-4), Fr(6)]))
Bt = {'dc0': Fr(2), 'l': Fr(3), 'z': Fr(1, 2), 'y': Fr(-1), 'x': Fr(5, 3)}; Bq = {'z': Fr(7, 3), 'y': Fr(-2, 5)}
def F(a): return expect([Bt, Bq], [pco(v['p'], 'p', 1), D(), Yst(v['l'], 'l'), pco(a, 'a', 0), Xi(v['u'], v['y']), V(v['z']), Yst(v['y'], 'y'), W(v['x']), mu()]).body()
def lim(c, k): return [float(F(v[c]+Fr(1, 10**j))*Fr(1, 10**(j*k))) for j in (6, 9)]
dbl = lim('u', 2); print('(a-u)^2 X(a)K_v as a->u:', dbl); assert abs(dbl[1]) > 1e-6 and abs(dbl[1]/dbl[0]-1) < 1e-4
# expected coefficient from -1/4(d_a+2d_A): (1/2) e^{2phi}b(u) replacing Xi
for c in 'zyx':
    r = [float(F(v[c]+Fr(1, 10**j))) for j in (6, 9)]; print('regular at', c, r); assert abs(r[0]-r[1]) < 1e-4*abs(r[1])+1e-12
# attached source J O: regular at both, so D531's collapse is right for X0 K
def FK(a): return expect([Bt], [pco(v['p'], 'p', 1), D(), Yst(v['l'], 'l'), pco(a, 'a', 0), JJ(v['z']), OO(v['x']), mu()]).body()
for c in 'zx': assert abs(float(FK(v[c]+Fr(1, 10**6))-FK(v[c]+Fr(1, 10**9)))) < 1e-3
print('X(a) regular on J O: PASS (D531 section 4 unaffected)')
# (2) D531 section 6 parent contact with the true circle
def contact(Ra, Na, n=40, al=3, rho=1/6):
    q, qw = K.gauss(0, 1, n); q = q[:, None]; qw = qw[:, None]; L, lw = K.gauss(0, 1, n); L = L[None]; lw = lw[None]
    t = K.RD(1)/(2*al); f = lambda h: 1+h/(al*(1-t*h)); J = lambda h: 1/(al*(1-t*h)**2); out = 0
    for s, mm in K.PIECES:
        z1, y1, zp, yp, x1, u1 = K.upper(s, mm, q, al, rho); z, y, x, u = f(L*z1), f(L*y1), f(L*x1), f(L*u1)
        ws = [0] if Ra is None else Ra*np.exp(2j*np.pi*(np.arange(Na)+.3)/Na)
        for wa in ws:
            a = f(wa)
            for b1, co in ((x1, y1*zp-z1*yp), (y1, -x1*zp), (z1, x1*yp)):
                b = f(L*b1)
                val = -(b*b/(a*a*(a-b)))*(a-x)**2*(a-z)*(a-y)**4*a*(u-y)**2/(u*y*y*(a-u)*(a-y)**2)*(-1/(a-b)+2/(a-x)+1/(a-z)-2/(a-u))/4
                out = out+s*mm*np.sum(qw*lw*L*J(L*z1)*J(L*y1)*J(L*x1)/J(L*b1)*co*val/((x-z)*(x-y)**2*(z-y)))/len(ws)
    return complex(out)
c0 = contact(None, 1); c1 = contact(.5, 32, 30); c2 = contact(.65, 48, 36)
print('D531 (4) contact: centre', c0, ' true X0 circle', c1, c2)
assert abs(c0+1.7263099964721e-7j) < 1e-19 and abs(c1-c2) < 1e-17 and abs(c1-c0) > 1e-8
