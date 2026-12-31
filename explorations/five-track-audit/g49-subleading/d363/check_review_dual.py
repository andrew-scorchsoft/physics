"""Independent D363 tests. No transition weights, spectral limits or subtraction schemes inferred."""
from itertools import permutations
from math import gcd, comb
import numpy as np
import sympy as sp
from scipy.special import kv, kvp, erfcx
from scipy.integrate import quad
from scipy.linalg import expm


def check_polynomial():
    # Complex Euclidean null data, away from forward and crossed singularities.
    op = sp.pi
    ls, g, beta = sp.symbols('ls g beta', positive=True)
    T = 1 / ((2*op)**3 * g * ls**4)
    T4 = T/beta
    assert sp.simplify((beta*T4/sp.sqrt(T))**4 * (4*op**4*ls**8*g**2)/8
                       - 1/(128*op**2)) == 0
    for a,b in [(3,4),(5,12),(-7,24)]:
        h = sp.I*sp.sqrt(a*a+b*b)
        p = [sp.Matrix([0,0,r,h,0,0]) for r in (-sp.I*h, sp.I*h)]
        p += [sp.Matrix([j*a,0,j*b,-h,0,0]) for j in (1,-1)]
        assert all(k.dot(k) == 0 for k in p) and sum(p,sp.zeros(6,1)) == sp.zeros(6,1)
        s,t,u = [-2*p[0].dot(k) for k in p[1:]]
        assert s+t+u == 0 and s*t*u != 0
        V = s*s + t*t + u*u
        for colours,expected in [((4,)*4,V/8), ((4,4,5,5),-t*u/4),
                                 ((4,5,4,5),-s*u/4), ((4,5,5,4),-s*t/4)]:
            E = sp.eye(6)
            F = [k*E[:,i].T-E[:,i]*k.T for k,i in zip(p,colours)]
            # Polarise the full invariant at a single matrix argument.
            pol = sum(sp.trace(F[i]*F[j]*F[k]*F[l])
                      - sp.trace(F[i]*F[j])*sp.trace(F[k]*F[l])/4
                      for i,j,k,l in permutations(range(4)))
            assert sp.simplify(pol/16-expected) == 0
    print('Twelve six-dimensional t8 polarisations and static source normalisation pass')


def check_periodisation(A,q,w,y,k,T):
    # Direct finite-p sum at each sampled axion. Gaussian regulator on z,
    # extrapolated by cancellation of the first six powers of its parameter.
    pi = np.arccos(np.longdouble(-1))
    W = w*np.sqrt(2*pi*T*A)
    kap2 = W/w/(2*T**2)
    x = np.arange(128, dtype=np.longdouble)/128
    p = np.arange(-48*q,48*q+1)[:,None]
    z = p/np.longdouble(q)-x
    def divisors(n):
        return [i for i in range(1,n+1) if n%i == 0]
    weights = np.array([sum(j**3 for j in divisors(w*gcd(u,q))) for u in p[:,0]])[:,None]
    msq = (2*pi*q)**2*(z*z/y+y)/A
    dy = (2*pi*q)**2*(1-z*z/y**2)/A
    dx = -2*z*(2*pi*q)**2/(A*y)
    rp = kap2*y*(1+W/np.sqrt(msq))*(dy-1j*dx)
    rn = rp.conj()
    K = np.exp(-2j*pi*k*x)*weights
    def mode(t):
        kernel = K*np.exp(-t*z*z)
        return np.array([(kernel*f).sum(axis=0).mean() for f in (rp,rn,rp*rn)])
    c = sum(d*(q//d)**3*sum((w//a)**3 for a in divisors(w) if gcd(a,q//d)==1)
            for d in divisors(gcd(q,k)))
    a = float(2*pi*k*y)
    F = -4*pi*w*np.sqrt(A*y)/(k*T)
    def r(sign):
        return q*c*F*((.5+sign*a)*kv(1,a)+a*kvp(1,a))
    target = [r(1),r(-1),q**3*c*12*np.sqrt(2)*pi**2.5*w*np.sqrt(y)*kv(2,a)/(k**2*T**2.5)]
    errors = []
    for h in (.026, .029):
        obs = sum((-1)**(j+1)*comb(7,j)*mode(h*j) for j in range(1,8))
        errors.append(max(abs(obs/target-1)))
    return max(errors)


def check_fourier():
    tests = [check_periodisation(A,q,2,.15,k,.72)
             for q,k in [(1,1),(2,1),(2,2),(4,2),(3,3)] for A in (.45,2.)]
    print('Direct weighted lattice, two chiralities and product, max fractional error',max(tests))
    assert max(tests) < 2.e-6


def check_trace():
    # The four independent directed links must occur together on any closed
    # path. Hence [j^4] after setting j_i=j is exactly the mixed derivative.
    # The charge-zero block is even, the +/-1 blocks odd.
    eta = .27
    h0 = np.arange(4)*eta
    angle = np.exp(2j*np.pi*np.arange(96)/96)
    for b in (1.2, 2.3, 4.1):
        t = np.exp(-b)
        angular = []
        for j in .13*np.exp(2j*np.pi*np.arange(32)/32):
            Z = np.zeros_like(angle)
            energy = Z.copy()
            for Q in (0,1,-1):
                U = np.eye(4,k=1)
                U[3,0] = 1+abs(Q)
                h = h0 + abs(Q)
                d = np.diag(expm(-b*(np.diag(h)-j*U)))
                w = (-1)**Q * angle**Q
                Z += w*d.sum()
                energy += w*((h-Q)@d)
            angular.append([np.mean(v/angle)/j**4 for v in (np.log(Z),energy/Z)])
        logZ, excess = np.mean(angular,axis=0)
        # Analytic solution from the four eigenvalues of the cyclic block.
        D = np.sqrt(1-4*t*t)
        a = 2*t/(1+D)
        z0 = np.exp(-b*h0).sum()
        R = b*(-np.expm1(-b*eta))**3/(6*eta**3*z0)
        expected = -R*a/D
        dlog = 1/b + 3*eta/np.expm1(b*eta) + h0@np.exp(-b*h0)/z0 - 1/D - 4*t*t/D**2
        assert abs(logZ-expected)<2.e-11
        assert abs(4*logZ-b*excess-b*(dlog+1)*expected)<2.e-11
        assert a/D > t + 3*t**3
    print('Full signed twisted ratio, neutral subtraction and energy insertion pass')


def check_limits():
    # A smooth finite-gap control for the order of the two limits.
    for b in (1.,11.,100.):
        for delta in (1e-6,.04,1.):
            z = b*delta
            numeric = quad(lambda s: np.exp(-s)*s/(np.sqrt(s+z)+np.sqrt(z)),0,np.inf,
                           epsrel=2e-12,epsabs=2e-12,points=None)[0]
            assert abs(numeric - np.sqrt(np.pi)/2*erfcx(np.sqrt(z))) < 1.e-10
    assert erfcx(1e-8)>.99999 and erfcx(1e8)<1.e-7
    # Count heat labels with b delta E < 1 in the model asymptotics.
    for p,c in ((4/3,1.5),(2/3,1.5*2**(2/3))):
        b = 7.
        def crossover(g):
            delta = g**(4/3)/(2*np.pi)**(2/3)
            return (b*delta*c)**(-1/p)
        power = np.log2(crossover(.005)/crossover(.01))
        assert abs(power-(1 if p>1 else 2))<1.e-12
    print('Nonuniform edge limit and two characteristic heat scales pass')


if __name__ == '__main__':
    check_polynomial()
    check_trace()
    check_fourier()
    check_limits()
