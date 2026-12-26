"""Compare c, Omega and K from the scaled ODEs with the variational calculation in f2.py."""
import math, numpy as np, f2
from hypotheses import star, pieces
for s, th in ((1/3, .6), (1, .5), (.1, .95), (1, .9)):
    R = f2.star(th*s, s, dx=-3.5); S = star(s, th)
    c2 = R['ma']*R['n']/R['R']; O2 = -R['Za']*R['n']/(R['z']-R['v'])
    vs = [pieces(s, th, math.exp(l), *u[:3])['v'] for l, u in zip(S.t, S.y.T)]
    for fr in (.5, .8, .97):
        i = int(fr*len(c2)); f = lambda k: np.interp(R['v'][i], vs, S.y[k])
        print('s=%.3f theta/s=%.2f v=%.4f  c %.5f %.5f  Omega %.5f %.5f  K %.4f %.4f' % (s, th, R['v'][i], c2[i], f(4), O2[i], f(3), R['K'][i], math.tan(f(2))))
