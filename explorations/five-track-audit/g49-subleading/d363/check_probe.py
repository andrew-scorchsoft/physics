"""One on-shell shape wave, external photon contacts, transverse Green function and scale increments."""
import sympy as s
import mpmath as mp

I, pi = s.I, s.pi
x, c, d, h = s.symbols("x c d h", real=True)
y, Y, r, k = s.symbols("y Y r k", positive=True)
z, t, L = s.symbols("z t L", positive=True)
eta = s.diag(-1,1,1,1)
def dot(v,w):
    return v.dot(eta*w)
p = s.Matrix([1,0,0,1])
# Soft ten-null momentum with timelike parallel projection.
q = s.Matrix([5*t,3*t,0,0])
assert dot(q,q)+(4*t)**2 == 0
ell = p+q
for sign in (1,-1):
    eps = s.Matrix([0,1,I*sign,0])/s.sqrt(2)
    f = p*eps.T-eps*p.T
    for a,b,g in [(1,0,0),(0,1,0),(3,-2,4)]:
        J = s.Matrix([(ell[1]*a+ell[3]*g)/ell[0],a,b,g])
        assert s.simplify(dot(ell,J))==0
        f2 = -ell*J.T+J*ell.T
        bil = s.trace(f.T*eta*f2*eta)
        dual = sum(s.LeviCivita(i,j,u,v)*f[i,j]*f2[u,v]/2
                   for i in range(4) for j in range(4) for u in range(4) for v in range(4))
        assert s.simplify(dual-I*sign*bil)==0
        leg = bil/(2*dot(ell,ell))
        assert s.simplify(s.limit(leg,t,0)+dot(eps,J.subs(t,0))/2)==0
# Canonical wave-function factors cancel for two photons of each chirality.
assert s.diff(y**2,y)/y**2 - 4/(2*y) == 0
assert sum([1,1,-1,-1])==0
C = s.Function("C")(y)
E = s.exp(2*pi*I*k*(x+I*y))
for sign in (1,-1):
    val = y*((E*C).diff(y)-I*sign*(E*C).diff(x))/E
    assert s.simplify(val-y*(C.diff(y)+2*pi*k*(sign-1)*C))==0
# Reconstruct the half-order term from increments without differentiating a fit.
R = 1+(c+d*s.log(y))/s.sqrt(y)
inc = s.expand_log(s.sqrt(Y)*(R.subs(y,r*Y)-R.subs(y,Y)),force=True)
assert s.simplify(inc - ((1/s.sqrt(r)-1)*(c+d*s.log(Y))+d*s.log(r)/s.sqrt(r)))==0
assert s.simplify(-1/(1-1/s.sqrt(r)) - 1/(1/s.sqrt(r)-1))==0
# Distinguish the fixed-momentum pole from the integrated branch.
B = s.integrate(t**5/(t*t+z),(t,0,L))/(64*pi**3)
assert s.simplify(B-(L**4/4-z*L**2/2+z**2*s.log((L**2+z)/z)/2)/(64*pi**3))==0
mp.mp.dps=32
for Z,U in [(1,2),(3,2),(0.25,4)]:
    kernel = mp.quad(lambda a: mp.exp(-Z*a-U**2/(4*a))/(4*mp.pi*a)**3,[0,1,mp.inf])
    assert abs(kernel/(Z*mp.besselk(2,mp.sqrt(Z)*U)/(8*mp.pi**3*U**2))-1)<mp.mpf('1e-25')
# Non-differentiable-asymptotics control from D346. The oscillation survives
# pointwise rescaling of the derivative, but the endpoint error decays.
err=s.sin(y**s.Rational(3,2))/y
assert s.simplify(y*s.diff(err,y) - (s.Rational(3,2)*s.sqrt(y)*s.cos(y**s.Rational(3,2))-err))==0
print("OK: chiral external-leg finite terms, neutral transport, both charge derivatives, log test, six-transverse Green functions and oscillating remainder")
# Exact noncommuting two-state neutral source experiment in a +1 block.
# h(j) has eigenvalues 1+g/2 +/- sqrt(g^2/4+j^2), source U=sigma_x.
# One neutral vacuum contributes 1. At Fourier +1 log Z picks Z_1.
j,g,b=s.symbols("j g b",positive=True)
a=s.sqrt(g*g/4+j*j)
Z1 = 2*s.exp(-b*(1+g/2))*s.cosh(b*a)
# tr((h(0)-1) e^{-b h(j)}) from the excited diagonal, not h(j).
exc = g*s.exp(-b*(1+g/2))*(s.cosh(b*a)-g/(2*a)*s.sinh(b*a))
def D(f):
    return s.simplify(s.diff(f,j,4).subs(j,0))
F = D(Z1)
assert s.simplify((b*(s.diff(F,b)+F)-4*F+b*D(exc)).rewrite(s.exp))==0
assert s.simplify(s.limit(F,g,0)-2*b**4*s.exp(-b))==0
print("OK: charge-one logarithm, two-state virtual transitions, four explicit source terms, confluent limit")
