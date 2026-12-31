"""Checks for AUDIT-EXAMPLE. The uniform disk proof is in the note."""
from math import e, exp, log, pi, sqrt
from fractions import Fraction
import mpmath as mp
import sympy as sp

# A dimensionless change of units cannot adjust the ratio B/C^2.
b, z, y, C = sp.symbols("b z y C", positive=True)
L = sp.Symbol("L")
h2 = (1+4*z+3*z**2-2*z**2*L)/(2*(1+z)**3)
h3 = (z*h2+sp.Rational(1,3))/(1+z)
rho2 = y**2/(1+y)**3
rho3 = y**3/(1+y)**4
assert sp.cancel((rho3-z*rho2/(1+z))/(y-z)-rho2/((1+y)*(1+z))) == 0
assert sp.integrate(rho2/(1+y), (y, 0, sp.oo)) == sp.Rational(1,3)
c, d, m = sp.Rational(1,3)+b/2, sp.Rational(1,6)+b/2, sp.Rational(1,3)-3*b/2
assert sp.cancel(sp.series(h3+b*h2, z, 0, 3).removeO()
                 -c-d*z-(m-b*L)*z**2) == 0
s, t, r, ell = sp.symbols("s t r ell")
X = (s, t, -s-t)
logs = sp.symbols('Ls Lt Lu')
V = sum(w**2 for w in X)
P = sp.prod(c+d*r*w+(m-b*l)*(r*w)**2 for w, l in zip(X, logs))
P2 = sp.series(P, r, 0, 3).removeO()
Q = c**2*m-c*d**2/2
assert sp.expand(P2-c**3-r**2*(Q*V-b*c**2*sum(l*w**2 for l,w in zip(logs,X)))) == 0
assert Q.subs(b,0) == sp.Rational(7,216)
assert sp.expand(V**2).coeff(s,4) == 4
eta, a2 = 8*sp.pi**2*b/c**4, C*c/(8*sp.pi**2*b)
assert sp.cancel(eta*a2*c**3-C) == 0
assert sp.cancel(eta*a2**2*b*c**2-C**2/(8*sp.pi**2)) == 0
assert sp.cancel(eta*a2**2*(2*c**2*b*ell)/2-C**2*ell/(8*sp.pi**2)) == 0
assert sp.cancel((128*sp.pi**2/4)/(128*sp.pi**2/8)**2-1/(8*sp.pi**2)) == 0
bad = 5*pi**2/6*(8/21)**2
assert bad > 1
print(f"Low-energy matching passed. Original matched Im f_0(1) >= {bad:.6f} > 1")

# Exact angular operator and the lower-bound constants in the proof.
x = sp.Symbol('x')
f = sp.Function("f")(x)
def angular(F):
    return -sp.diff((1-x*x)*sp.diff(F,x),x)

expected = ((1-x*x)**2*sp.diff(f,x,4)-8*x*(1-x*x)*sp.diff(f,x,3)
            +(14*x*x-6)*sp.diff(f,x,2)+4*x*sp.diff(f,x))
assert sp.expand(angular(angular(f))-expected) == 0
for j in range(10):
    k = 4*(j+1)**2
    assert sum(Fraction(4*n+3,2*k+2*n+3) for n in range(j)) <= Fraction(1,4)
assert exp(-8)/8640*3/(17*9**4) > 1e-13
assert 9*2**10*exp(5/3) < 5e4
assert 4*(1+8+8+4)*24*4**4*5e4 < 1e11
assert 2*2**(.75)*4*.5**(.25) < 12
assert 2*(1.5+pi+4/e)+1/3 < 20
assert 2*5*2**(.75) < 20
assert (1+4*.01+3*.01**2)/2+.01**2*(pi-log(.01)) < .521
assert 5/12*1.05**2*1.01**3 < .5
assert 81*pi/4 < 64
assert 64*400*1e4*101/pi < 1e10
err = 64*1e-40*1e22/(pi*1e-13)
assert err < .00021 and (sqrt(.5)+sqrt(err))**2 < 1
print("Uniform disk constants passed")

# Independent integration of the spectral profile on the spacelike axis
# and a subtracted Cauchy principal value on the timelike axis.
mp.mp.dps = 75
def g2(w):
    if abs(w+1) < mp.mpf("1e-8"):
        return mp.fsum(2*(1+w)**k/((k+1)*(k+2)*(k+3)) for k in range(11))
    if w == 0:
        return mp.mpf(1)/2
    logminus = mp.log(abs(w))-(mp.j*mp.pi if w > 0 else 0)
    return (1+4*w+3*w*w-2*w*w*logminus)/(2*(1+w)**3)

def g(w,B):
    return ((w*g2(w)+mp.mpf(1)/3)/(1+w) if w != -1 else mp.mpf(1)/4)+B*g2(w)

def spectral(w,B):
    # y=u/(1-u). For w>0 subtract the pole residue in u before integrating.
    p = w/(1+w) if w != -1 else None
    phi = lambda u: u*u*(u+B)
    if w <= 0:
        return mp.quad(lambda u: phi(u)/(u-w*(1-u)), [0,1])
    reg = mp.quad(lambda u: u*u+u*p+p*p+B*(u+p), [0,1])
    return (reg+phi(p)*(mp.log((1-p)/p)+mp.j*mp.pi))/(1+w)

for beta in (mp.mpf("1e-40"), mp.mpf(".01")):
    for W in ("-100", "-1.01", "-1", "-.001", ".01", "1", "4", "100"):
        w = mp.mpf(W)
        assert abs(g(w,beta)-spectral(w,beta)) < mp.mpf('1e-60')

# Direct half-integral of the failed original S wave.
old = 4*mp.pi*mp.im(g2(mp.mpf(1)))*mp.quad(
    lambda u: (3+(1-2*u)**2)/2*g2(-u)*g2(u-1), [0,.5,1])
assert bad < old < 1.28
print(f"Spectral integrals passed. Original matched Im f_0(1) = {float(old):.9f}")

# Independent check of the physical scaling with a tiny but finite b.
# Use M_pl=1, mu^2=1, s>0, t/s=-1/4, and s small enough that a*s << b.
mp.mp.dps = 235
beta = mp.mpf("1e-40")
c0 = mp.mpf(1)/3+beta/2
d0 = mp.mpf(1)/6+beta/2
m0 = mp.mpf(1)/3-3*beta/2
eta0 = 8*mp.pi**2*beta/c0**4
C0, B0 = 2*mp.pi**3, mp.pi**4/2
a = mp.sqrt(C0*c0/(8*mp.pi**2*beta))
S = mp.mpf("1e-60")
xs = [S/a, -S/(4*a), -3*S/(4*a)]
V0 = sum(w*w for w in xs)
Vd = a*a*V0
E = Vd**2*mp.sinc(mp.sqrt(Vd))**10
base = Vd*mp.fprod(g(a*w,beta) for w in xs)
lam0 = -c0**2*m0+c0*d0**2/2+beta*c0**2*mp.log(a)
logsum = sum(w*w*(mp.log(abs(w))-(mp.j*mp.pi if w>0 else 0)) for w in xs)
for coeff in (-1,0,1):
    lam = lam0+coeff*beta*c0**2
    value = eta0*(base+lam*E)
    got = ((value-C0*V0)/V0+B0*logsum)/V0
    assert abs(got-coeff*B0) < mp.mpf("1e-14")
print("Physical ray with the exact tree, full logarithm and three different local terms passed")
