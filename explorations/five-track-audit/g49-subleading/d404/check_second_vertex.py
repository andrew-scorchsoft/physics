#!/usr/bin/env python3
"""Independent doubled-strip residue check. Dependencies: numpy, sympy.
No numbers from the whole-amplitude sum enter this calculation.
"""
from itertools import combinations
import numpy as np
import sympy as sp

pi = np.pi


class Elliptic:
    """Arguments w of period 2 pi, q=exp(-pi t). Common factors divide out."""
    def __init__(self, t):
        self.t = t
        self.q = np.exp(-pi*t)
        self.terms = int(np.ceil(2 + np.sqrt(45/(pi*t))))
        self.d1 = self.theta(1, 0., 1)
        self.c0 = self.theta(2, 0.)

    def theta(self, j, w, d=0):
        return sum(((-1)**k if j == 1 else 1)*self.q**(k*(k+1))
                   *(k+.5)**d*(np.sin if j == 1 else np.cos)((k+.5)*w+d*pi/2)
                   for k in range(self.terms))

    def E(self, w):
        return self.theta(1, w)/self.d1

    def C(self, w):
        return self.theta(2, w)/self.c0

    def F(self, w):
        return self.theta(1, w, 1)/self.theta(1, w)

    def G(self, w):
        return self.theta(2, w, 1)/self.theta(2, w)

    def cm(self, xs, es, charges):
        """Normalised large-space product of de Lacroix et al. (C.1)."""
        assert len(xs) == len(es)+1 and sum(k for k, _ in charges)==0
        moment = sum(xs)-sum(es)+sum(k*z for k,z in charges)
        ans = 1
        for e in es:
            ans = ans*self.C(moment-e)
        for x in xs:
            ans = ans/self.C(moment-x)
            for e in es:
                ans = ans/self.E(x-e)
        for points in (xs, es):
            for x, y in combinations(points, 2):
                ans = ans*self.E(x-y)
        for (k, x), (l, y) in combinations(charges, 2):
            ans = ans*self.E(x-y)**(-k*l)
        return ans


def root(n, axis):
    shape = [1]*4
    shape[axis] = n
    return np.exp(2j*pi*(np.arange(n)+.31)/n).reshape(shape)


def local(origin, mode, eps):
    """Circle mapped back to w. Both maps have unit first derivative."""
    if mode == 'strip':
        return origin+eps
    assert mode in ('D','blend')
    A, B = np.exp(1j*origin), np.exp(-1j*origin)
    f = eps*(1j*A)/(A-B)
    disp = -1j*np.log((1-f*B/A)/(1-f))
    # Interpolate the *inverse* germs. The blend becomes D near joins.
    chi = np.sin(2*origin)**2 if mode == 'blend' else 0.
    return origin+(1-chi)*disp+chi*eps


def contour(test, u, r, h, mode, n):
    """Full C.1 before taking either constant term. Spectral derivatives:
    first Fourier coefficient on a small circle for 2 d_x + d_y, and d_l.
    No use of the proposed simplification or a theta identity here.
    """
    e, a, b = test, u, -u
    rad = .09*min(.9, u, pi*e.t/2)
    s = local(b, mode, .58*rad*root(n, 0))
    Y = local(a, mode, rad*root(n, 1))
    d = (rad/19)*root(n, 2)
    dl = (rad/42)*root(n, 3)
    x, y = Y+2*d, Y+d
    weight = -1+h*(e.F(y-a)-e.F(y-b))
    def dxy(block):
        return np.mean(weight*block/d)
    matter = (e.C(a-b)/e.E(a-b))*dxy(e.cm((s,r), (x,), ((2,y),(-1,a),(-1,b))))
    def ghost(z,w):
        return -dxy(e.cm((s,r,z+dl), (x,w), ((2,y),(-2,z)))/dl)
    return np.array([matter, ghost(a,b), ghost(b,a)])


def analytic(e,u,r,h,mode):
    """Closed expressions, before Ramond vacuum spin weight."""
    x,y = r-u, r+u
    F,G = e.F, e.G
    R = (e.C(x)*e.E(y))/(e.C(y)*e.E(x))
    m = h*(F(2*u)+F(x)-G(y))
    chi = {'D':0., 'strip':1., 'blend':np.sin(2*u)**2}[mode]
    delta = (1-chi)*.5*h/np.tan(u)
    return np.array([m, h*(G(y)-F(y))+delta,
                     R**2*(2+h*(G(x)+2*G(y)-3*F(x))+delta)])


def test_contours():
    for t,u,h,phase in [(.62,.68,.81,.44), (1.1,1.03,0.,-.8),
                        (2.0,.87,1/np.tan(.87),1.23)]:
        e = Elliptic(t)
        r = phase+1j*pi*t
        for mode in ('D','strip','blend'):
            raw = contour(e,u,r,h,mode,11)
            exact = analytic(e,u,r,h,mode)
            err = max(abs(raw-exact))
            print('t, u, mode, C.1 component error:', t, u, mode, f'{err:.3g}')
            assert err < 1e-7


def ward():
    # Fixed r, finite t. K has endpoint order xi(b)-xi(r).
    for t,u,r in [(.39,.8,.72+.37j), (.62,1.1,-1.2+.9j), (1.4,.65,1.72+.23j)]:
        e = Elliptic(t)
        def fp(v):
            return e.theta(1,v,2)/e.theta(1,v)-e.F(v)**2
        def K(s,z):
            return -e.C(2*s)/e.E(2*s)*e.C(z-s)/e.C(z+s)*e.E(z+s)/e.E(z-s)
        def derivative(f,c):
            d = .016*root(16,0)
            return np.mean(f(c+d)/d)
        ds = derivative(lambda s:K(s,r),u)
        dz = derivative(lambda z:K(u,z),r)
        # Horizontal matter contractions and the c dxi term.
        lhs = -2*fp(2*u)+2*fp(r-u)+dz
        assert abs(lhs-ds) < 2e-10 and abs(lhs+ds)>1e-4
        assert abs(K(u,r)+e.F(2*u)+e.F(r-u)-e.G(r+u)) < 2e-11
        print('transverse Ward residual:', f'{abs(lhs-ds):.3g}')


def algebra():
    # Auxiliary BRST residue and BPZ pairing in <ccc>=d Vandermonde.
    d,x,y,z = sp.symbols('d x y z')
    vand = d*(x-y)*(x-z)*(y-z)
    cdc_c = sp.diff(vand,y).subs({y:x,z:0})
    c_dcc = sp.diff(vand,y).subs({y:0,z:0})
    qk = -1*(-1)**2*(-2)*x**4/x**5
    kappa = sp.simplify(qk*x*cdc_c*(-1/x**2))
    phi = sp.simplify(c_dcc*(-1/x**2))
    assert kappa == 2*d and phi == -d
    # g(a,a) of mirror term is -R^2. Expand at x=y=a.
    v,w,h,F0,Fx,Gx,Gy,R = sp.symbols('v w h F0 Fx Gx Gy R')
    lx = -2*F0+Fx-3*Gx+2*Gy
    ly = 4*F0+4*Gx-4*Gy
    g = -(R**2)*(1+v*lx+w*ly)
    M = h/w-1-h*F0
    f = ((2*sp.diff(M*v*g,v)+sp.diff(M*v*g,w)).subs(v,w)).expand()
    assert sp.simplify(f.coeff(w,-1)+h*R**2) == 0
    assert sp.simplify(f.coeff(w,0)-R**2*(2+h*(Gx+2*Gy-3*Fx))) == 0
    u,L = sp.symbols('u L',positive=True)
    lower = 2*sp.atan(1/(2*L))
    U = sp.pi/2-lower
    I = L-1/(4*L)-U
    assert sp.simplify(sp.expand_trig(sp.cos(lower))/sp.expand_trig(sp.sin(lower))-L+1/(4*L))==0
    assert sp.limit(16*I-16*L,L,sp.oo)==-8*sp.pi
    assert sp.limit(2*(12*I+4*U)-24*L,L,sp.oo)==-8*sp.pi
    assert sp.limit(2*(10*I+4*U)-20*L,L,sp.oo)==-6*sp.pi
    # Smooth return to D at the ends changes this by O(1/L).
    assert -4*sp.integrate(4*sp.cos(u)**4,(u,0,sp.pi/2))==-3*sp.pi
    print('raw BPZ, first-order residues and definite integrals checked')


if __name__ == '__main__':
    algebra()
    ward()
    test_contours()
