#!/usr/bin/env python3
"""D390 FULL-NECK, slow part: eight explicit theta, all ghosts (two processes, several minutes).

A. The four neck terms of the (4,4) placement with changers on w, wbar, theta_0, theta_4.  '1110' etc = which of photon 2's own four
   theta have been left beside photon 2 (1) or are beside photon 1 (0).
B. Noise: shift zeta by one part in 1e9.  Nothing real can respond, so the response is roundoff.  At zeta = 1000 it is of order ten
   or more, so those rows are NOT used; only zeta = 0.01 and 100 are.
C. Changers beside their own photon: dressed/bare against the product of the two one-photon factors."""
import time
from multiprocessing import Pool
import numpy as np
from check_full_neck import *
H = (0, 0, 0, 0)
R8 = lambda s: -np.pi**8*KT**2*KB**2*(s/(AL*KT*KB))**2


def neck(a):
    s, sc, v, w = a; r = .06*sc; rb = .15 if v < 1 else .3
    l = Ldist(4, 4, s, (0, 4), True, True, v, nr=[4, 4, 4, 4, 5, 5, 5, 5], only=[H+w], pro=tuple(sc*x for x in (.3, -.34, .26, -.21)),
              rp=[r, .02, .024, .016, r, rb, rb*1.15, rb*.87])[H+w].sum()
    u = min(v, 1/v); return a, l/bareZ(s)/R8(s)*2*s/((1-u)/(1+u))**(2*s)


def local(a):
    s, v, sc = a; kt = k1*(s/(AL*KT*KB)); wh = H+(1,)*4
    b = corrG([(FV(bot2, k2), Z(1.), k2), (lift(boson0(bot1, kt)), Z(v), kt)], wop(1), wop(-1))
    return a, omB(4, 4, s, (2, 2), v, pro=tuple(sc*x for x in (.3, -.34, .26, -.21)), nu=3, rp=.004*sc, rm=.05*sc, wr=[wh])[wh]/b/R8(s)


if __name__ == '__main__':
    t0 = time.time(); three = ((1, 0, 1, 1), (1, 1, 0, 1), (1, 1, 1, 0)); one = (1, 0, 0, 0)
    with Pool(2) as P:
        for s in (1.7, 2.34, 3.3):
            o = [x for _, x in P.imap(neck, [(s, .025, .01, w) for w in three]+[(s, .025, 100., one)])]; N = sum(o[:3])-o[3]
            print('A s=%.2f' % s, 'three at zeta->0', np.round(o[:3], 4), ' one at zeta->inf', np.round(o[3], 4), ' N =', np.round(N, 3), '[%.0fs]' % (time.time()-t0), flush=True)
            assert max(abs(x+1) for x in o[:3]) < 5e-3 and abs(o[3]-1) < 5e-3
        for v, ok in ((100., True), (1000., False)):
            o = [x for _, x in P.imap(neck, [(2.34, .05, v*(1+e), one) for e in (0, 1e-9)])]; d = abs(o[0]-o[1])
            print('B zeta=%g: response to a 1e-9 shift %.1e, %s' % (v, d, 'usable' if ok else 'NOT usable'), flush=True); assert (d < 1e-3) == ok
        X = np.array([.1, .05, .025, .0125, .00625, .003125])
        for s in (.3, 1.7, 3.3):                 # one distance proves nothing: fit the constant left as the distance goes to 0
            r = np.array([x for _, x in P.imap(local, [(s, .4, sc) for sc in X])]).real-1; A = X[:, None]**np.arange(4)
            c = np.linalg.lstsq(A, r, rcond=None)[0]; bad = abs(A@c-r).max()
            print('C s=%.1f dressed/(R bare)-1 at six distances' % s, ' '.join('%.1e' % x for x in r), ': constant %.0e, fit misses by %.0e' % (c[0], bad), flush=True)
            assert abs(c[0]) < 2e-6 and bad < 1e-6
    print('ALL PASS [%.0fs]' % (time.time()-t0))
