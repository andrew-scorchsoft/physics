"""Compare c, Omega and K from the scaled ODEs with the variational calculation in f2.py."""
import math, numpy as np, f2
from scipy.optimize import brentq
from hypotheses import star, pieces
for s, th in ((1/3, .6), (1, .5), (.1, .95), (1, .9)):
    R = f2.star(th*s, s, dx=-3.5); S = star(s, th)
    c2 = R['ma']*R['n']/R['R']; O2 = -R['Za']*R['n']/(R['z']-R['v'])
    for fr in (.5, .8, .97):
        i = int(fr*len(c2)); 
        l = brentq(lambda l: s*math.exp(l)*S.sol(l)[0]-R['v'][i], S.t[0], S.t[-1], xtol=1e-13); f = lambda k: S.sol(l)[k]
        print('s=%.3f theta/s=%.2f v=%.4f  c %.7f %.7f  Omega %.7f %.7f  K %.6f %.6f' % (s, th, R['v'][i], c2[i], f(4), O2[i], f(3), R['K'][i], math.tan(f(2))))
