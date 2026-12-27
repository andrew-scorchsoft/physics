"""Exact reversal tests and two integrations of the ODD91 coefficient.
These checks do not estimate an asymptotic remainder from finite data.
"""
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

C = [80000,-893010,2729690,-4341160,3760800,-1336320]


def read(points, reverse=False, swap=False):
    # Lab grid in units of 1/16. Rational symmetric pulse values suffice
    # to test the transpose identity without floating point error.
    if reverse:
        points = [(64-t,64-x,y,z) for t,x,y,z in points]
    p = sorted(points)
    def precedes(a,b):
        t,x,y,z = (c-d for c,d in zip(b,a))
        return t>0 and t*t>x*x+y*y+z*z

    def weight(a,centre,use_gain):
        t,x,y,z = a
        d = max(abs(t-centre),abs(x-centre),abs(y),abs(z))
        return max(0,8-d)*(F(1,2)+F(z*z-y*y,64) if use_gain else 1)

    val = []
    result = F(0)
    for j,b in enumerate(p):
        v = weight(b,0,swap)
        for i,a in enumerate(p[:j]):
            if not precedes(a,b):
                continue
            m = sum(precedes(a,c) and precedes(c,b) for c in p[i+1:j])
            if m < 6:
                v += F(C[m],79403)*val[i]
        result += v*weight(b,64,not swap)
        val.append(v)
    return result


def reversal():
    gen = np.random.default_rng(91001)
    changed = 0
    for _ in range(40):
        pts = [tuple(int(a) for a in v) for v in gen.integers(-7,8,(20,4))]
        pts = [(t+i,x+i,y,z) for (t,x,y,z),i in zip(pts,[0]*6+[32]*8+[64]*6)]
        assert len(set(pts)) == len(pts)
        x,y = read(pts),read(pts,swap=True)
        assert x == read(pts,reverse=True,swap=True)
        assert y == read(pts,reverse=True)
        changed += x != y
    assert changed>30
    print("40 exact reversal checks. Unequal with gain kept at receiver:",changed)


def coefficient():
    # Cross covariance with Q. Compare direct gradient and integration by
    # parts against the actual tilted transverse measure.
    def p4(x):
        return np.exp(-4*np.log(.25-x*x)**2)
    def integral(f):
        return quad(lambda x:f(x)*p4(x),-.5,.5,epsabs=1e-17,epsrel=1e-11)[0]
    norm = integral(lambda x:1)
    direct = -4/25*128*integral(lambda x:x*x)/norm
    u,w = roots_legendre(144)
    y,z = np.meshgrid(u/2,u/2)
    mass = np.outer(w*p4(u/2),w*p4(u/2))
    dl = lambda x:16*x*np.log(.25-x*x)/(.25-x*x)
    by_parts = 4/25*np.sum(mass*4*(z*z-y*y)*8*(z*dl(z)-y*dl(y)))/mass.sum()
    assert abs(direct-by_parts)<1e-11
    print("Coefficient per unit b for R=4, ordinary vs Q:",direct,by_parts)


if __name__=="__main__":
    reversal()
    coefficient()
