#!/usr/bin/env python3
"""D390 CYLINDER-EIGHT: closed nested lines on the D(-1)/D3 cylinder, one photon with six lambda, two photons with eight.  About a minute.
Engine and integrals: long_cylinder_eight.py."""
import time; t0 = time.time()
from long_cylinder_eight import *


def say(nm, x, tol, more=True):
    print('%-122s %.1e' % (nm, x), flush=True); assert (x < tol if more else x > tol), (nm, x)
rel = lambda a, b: float(np.max(abs(np.asarray(a)/np.asarray(b)-1)))


# 1. one photon, six lambda: placements that used to disagree by 1-20 per cent
lo = (0, 1, 2, 3, 4, 5); h = (1.,)
v = [bottom1(3., h, lo, 16001, s, first=f, pos=p) for s, f, p in ((1, 0, None), (2, 1, None), (3, 0, np.arange(1, 7)/7), (4, 1, np.arange(1, 7)/7*.8+.02))]
say('1 one photon, six lambda, bottom: two picture placements, three sets of line positions, one order of the lines, X=3', rel(v, v[0]), 1e-5)
w = bottom1(3., h, (4, 0, 2, 5, 1, 3), 16001)
say('  another ORDER of the same lines differs (a real commutator, must fail)', rel(w, v[0]), .3, False)
bad = bottom1(3., h, lo, 16001, 1, pics='---+++', pos=np.array([.05, .1, .2, .8, .9, .95]))
say('  pictures --- +++ with a spurious pole crossed (must fail)', rel(bad, v[0]), .05, False)

# 2. massless part of the D(-1)-state average: X integral is zero, density need not be
nest = lambda seq: [tuple(q[1] for q in o) for o in lr(ls(seq[1:]), ls(seq[:1]))]
D = [np.mean([bottom1(X, h, o, 2003)[0] for o in nest((5, 0, 4, 1, 3, 2))])*np.exp(X)/X**3/(4-X) for X in (.5, .8, 1.2)]
say('2 six lambda, (leftmost+rightmost)/2 rule, added in the order 5,0,4,1,3,2: massless density = const d/dX[X^4 exp(-hX)]', rel(D, D[0]), 1e-3); assert abs(D[0]) > 1
say('  added in the order 0..5: no massless density at all (ratio to the above)', abs(np.mean([bottom1(1.2, h, o, 2003)[0] for o in nest(range(6))])*np.exp(1.2)/1.2**3/2.8/D[0]), 1e-3)

# 3. one photon, four and six lambda, FOUR theta on the edge: not equal at fixed X, but the excess is a total derivative
L8[7] = (3, -1); h1 = (1.,); four = (0, 1, 2, 7); D = []
for X in (.5, .8, 1.4): t = top1(X, h1, four, 2003); b = bottom1(X, h1, four, 2003); D.append(((t-b)[0])*np.exp(X)/X**2/(3-X))
say('3 one photon, four lambda, four theta on the edge: excess = const d/dX[X^3 exp(-hX)] at X=.5,.8,1.4', rel(D, D[0]), 1e-4); assert abs(D[0]) > 1
D = []
for X in (.5, .8, 1.4): t = top1(X, h1, lo, 2003); b = bottom1(X, h1, lo, 2003); D.append(((t-b)[0])*np.exp(X)/X**3/(4-X))
say('  six lambda: excess = const d/dX[X^4 exp(-hX)]', rel(D, D[0]), 1e-4)

# 4. two photons, eight lambda
for o, S, a, tol in ((ORA, 2., 0., 1e-4), (ORB, 3., .7, 1e-4)):
    b = bottom2(1.6, (1., 3.), o, 8009, 5, S=S, a=a); say('4 two photons, EIGHT lambda %s S=%g gauge %.1f, X=1.6: one theta on the edge / bottom - 1' % (o, S, a), rel(one2(1.6, (1., 3.), o, 8009, S=S, a=a), b), tol)
b = bottom2(1.5, (1., 3.), ORA, 8009, 5)
say('  two TOP photons, one theta of each on the edge, three round each, X=1.5', rel(tt2(1.5, (1., 3.), ORA, 1009), b), 1e-3)
r = tt2(1.5, (1., 3.), ORA, 1009, first=1)/b; print('   the same with every picture flipped: density ratio', np.round(r.real, 3), ' (total derivative; integrated in long_cylinder_eight.py tt)'); assert np.max(abs(r-1)) > .5
b = bottom2(1.5, (1., 3.), ORB, 8009, 5)
q = np.array([amp(1.5, (1., 3.), o, 1009, 1, ph0(T1, k1of(2.), 1), photon2=V2()) for o in lr([('t', i) for i in range(4)], ls(ORB))])/(-1j*(2./(AL*KB))**2)
say('  FOUR theta on the edge, eight lambda, X=1.5: average of 16 nestings / bottom - 1', rel(q.mean(0), b), 2e-2); say('   single nestings are far off (must fail)', np.max(abs(q/b-1)), 1., False)
print('all checks passed in %.0f s' % (time.time()-t0))
