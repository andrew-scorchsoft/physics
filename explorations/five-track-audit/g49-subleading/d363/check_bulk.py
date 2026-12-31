"""Soft massless pole, crossed mixed BPS state. No hard form factor assumed."""
import mpmath as mp
import sympy as sp

x, p, q = sp.symbols("x p q", real=True)
A, y, T, w, k, m, b = sp.symbols("A y T w k m b", positive=True)
pi, I = sp.pi, sp.I
G = A/y*sp.Matrix([[1, x], [x, x*x+y*y]])
for a in (x, y):
    for c in (x, y):
        assert sp.simplify(sp.trace(G.inv()*G.diff(a)*G.inv()*G.diff(c))) == 2*(a == c)/y**2
u = p-q*x
mom = sp.Matrix([q,p])
msq = sp.simplify((2*pi)**2*mom.dot(G.inv()*mom))
assert sp.simplify(msq - (2*pi)**2*(u*u+q*q*y*y)/(A*y)) == 0
W = w*sp.sqrt(2*pi*T*A)
kap2 = sp.sqrt(2*pi*T*A)/(2*T**2)
parts = []
for h in (-1, 1):
    D = y*(msq.diff(y) - I*h*msq.diff(x))
    assert sp.simplify(D + (2*pi)**2*(u-I*h*q*y)**2/(A*y)) == 0
    parts.append(D)
assert sp.simplify(parts[0]*parts[1] - msq**2) == 0
assert sp.simplify((sp.sqrt(msq)+W)**2 - (msq + 2*W*sp.sqrt(msq)+W**2)) == 0
# With f one null helicity wave, the equal-helicity Maxwell stress vanishes.
eta = sp.diag(-1, 1, 1, 1)
def f(z,h):
    v = sp.Matrix([1,0,0,z])
    a = sp.Matrix([0,1,I*z*h,0])/sp.sqrt(2)
    return v*a.T-a*v.T
for h in (-1,1):
    for j in (-1,1):
        a, c = f(1,h), f(-1,j)
        fc = sp.trace(a.T*eta*c*eta)
        t = a*eta*c.T + c*eta*a.T - eta*fc/2
        assert (t == sp.zeros(4)) == (h == j)
        assert sp.trace(t*eta) == 0 and t*sp.Matrix([1,0,0,0]) == sp.zeros(4,1)
        assert abs(fc) == 4*(h == j)
        fd = sum(sp.LeviCivita(i,l,r,s)*a[i,l]*c[r,s]/2 for i in range(4)
                 for l in range(4) for r in range(4) for s in range(4))
        assert fd == I*h*fc
# Fourier projection. Divide out the Bessel functions for the symbolic check.
def coeff(n):
    return (2*pi/sp.sqrt(A*y))**n * 2*sp.sqrt(pi)/sp.gamma(-sp.Rational(n,2))*(pi*k/y)**(-sp.Rational(n+1,2))
assert sp.simplify(2*kap2*W*coeff(1) + 4*pi*w*sp.sqrt(A*y)/(k*T)) == 0
assert sp.simplify(2*kap2**2*W*coeff(3) - 12*sp.sqrt(2)*pi**sp.Rational(5,2)*w*sp.sqrt(y)/(k*k*T**sp.Rational(5,2))) == 0
# Differentiate the unperiodised mass powers to integrable functions, independently
# integrate their real-line cosine transforms and undo differentiation.
X = sp.symbols('X', real=True)
mp.mp.dps = 42
for n in (1,3):
    d = n+1
    derivative = sp.diff((X**2+y**2)**sp.Rational(n,2), X, d).factor()
    fun = sp.lambdify((X,y),derivative,'mpmath')
    for Y,K in [(mp.mpf('0.57'),1),(mp.mpf('1.13'),2),(mp.mpf('1.79'),1)]:
        freq = 2*mp.pi*K
        obs = 2*mp.quadosc(lambda t: fun(t,Y)*mp.cos(freq*t),[0,mp.inf],omega=freq)/((1j*freq)**d)
        pred = 2*mp.sqrt(mp.pi)/mp.gamma(-mp.mpf(n)/2)*(mp.pi*K/Y)**(-d//2)*mp.besselk(d//2,freq*Y)
        assert abs(obs/pred-1)<mp.mpf('1e-26')
print("OK: torus normalisation, photon stress and helicities, shape derivatives, area scaling, six independent real-line Fourier checks")
