"""D274 exploratory checks, not new predictions."""
from math import pi, sqrt
import numpy as np
from scipy.optimize import brentq
from flow import H, i0, loop, pole


def moving_grid(u, nu, k, n=96):
    # Original unshifted momentum prescription, unlike attack.py.
    p = 2*pi*np.arange(n)/n
    dx = 2*(1-.6*np.cos(p)-.4*np.cos(k-p))
    dt = 4*np.sin(p/2)**2
    t = dx[:, None, None]+dt[None,:,None]+dt[None,None,:]
    def f(b):
        i = np.mean(1/(b+t))
        return b + nu + .96*np.sin(k/2)**2 - H**2*i/(1-u*i)
    return brentq(f, .001, 4., xtol=5e-15)


def motion():
    for u,v in [(2.2,.15), (0.,-2.), (0.,.30)]:
        b = brentq(lambda s:pole(s,u)[0]-v, .001, 4)
        i,i2 = loop(b)
        _,z,p = pole(b,u)
        d = (.30-v)*z + u*p
        tau = (i-b*i2)/(i2+(1-u*i)**2/H**2)
        m = 25/(1-tau/6)
        k = .001
        m2 = 6*k*k/(moving_grid(u,v,0)-moving_grid(u,v,k))
        print('U, nu, E, Q, M, M(grid), Q/M', u,v,25-b,25-b+d,m,m2,(25-b+d)/m)
        assert abs(m-m2)<3e-6 and 25-b < 25 < m
    w = sqrt(1-.30/(H**2*i0))
    u = w/(i0*(1+w))
    b = 1e-10
    v,z,p = pole(b,u)
    print('tangent U, d/B and asymptote',u,((.30-v)*z+u*p)/b,2*(1-2*w))
    assert abs(((.30-v)*z+u*p)/b-2*(1-2*w)) < .001


def flags():
    z = 6
    p = .1
    b,c = 1-4*p/3,1-8*p/9
    B = 1/(2-2*b/(3*c))
    A = 1-z*B
    def prob(u, slope):
        # Flag rotation computed by a two-level ground-state solve.
        vec = np.array([sqrt(1-p),sqrt(p)])
        perp = np.array([-vec[1],vec[0]])
        v = slope/(2*vec[0]*vec[1])
        mat = np.eye(2)-np.outer(vec,vec)-u*v*(np.outer(perp,vec)+np.outer(vec,perp))
        return np.linalg.eigh(mat)[1][1,0]**2
    def logs(u):
        ps,pe = prob(u,3*b*A/4),prob(u,3*b*B/4)
        a,d,e = 1-4*ps/3,1-4*pe/3,1-8*pe/9
        return np.log([a*d**z,a*a*d**(2*z-2)*e])
    shift = (logs(1e-6)-logs(-1e-6))/2e-6
    print('site and edge log slopes',shift)
    assert max(abs(shift+1))<1e-8
    for gap in (10.,100.,1000.):
        e=1.
        def ground(x):
            return np.linalg.eigvalsh([[e,-gap*x/2-e],[-gap*x/2-e,gap+e]])[0]
        def relative(x):
            return ground(x)-gap*(1-sqrt(1+x*x))/2
        q=(relative(-1e-5)-relative(1e-5))/2e-5
        assert abs(q-gap*e/(2*sqrt((gap/2)**2+e*e)))<1e-7
        print('penalty, Q/E',gap,q/relative(0))


def copies():
    # Count outermost cells. For independent random signs sum the
    # variances exactly. For a common sign all N^2 products survive.
    for n in [12,24,48,96]:
        x=np.arange(n)
        interior=(x>0)&(x<n-1)
        surface=n**3-int(interior.sum())**3
        N=n**3
        assert surface==6*n*n-12*n+8
        print('side, bias, surface, independent rms, ordered rms',
              n, N, surface, sqrt(N), sqrt(N**2))


if __name__=='__main__':
    motion()
    flags()
    copies()
