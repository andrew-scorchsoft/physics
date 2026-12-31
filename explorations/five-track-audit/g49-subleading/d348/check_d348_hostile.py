"""D348 hostile mathematical controls; no implementation of string vertices."""
import sympy as s
import mpmath as mp

v = s.symbols("v", positive=True)
for M in range(9):
    A, B = M+2, 3
    p = v**2-s.Rational(2*(A+1),A+B+2)*v+s.Rational(A*(A+1),(A+B+1)*(A+B+2))
    vals = []
    for n in range(3):
        w = v**(n+1)*(1-v)**2
        vals.append(s.integrate(s.expand(w*v**M*p),(v,0,1))/s.integrate(w,(v,0,1)))
    assert vals[:2] == [0,0] and vals[2] > 0
    if M == 0:
        assert vals == [0,0,s.Rational(1,98)]
    # Gaussian moment reproduces every monomial v^k.
    y = s.symbols("y", nonnegative=True)
    for k in range(M+3):
        assert s.integrate(s.exp(-y)*y**k,(y,0,s.oo))/s.factorial(k) == 1
    print("rational family", M, vals)

mp.mp.dps = 45
phi = lambda x: mp.exp(-2*x-1/x)
phidd = lambda x: phi(x)*((-2+1/x**2)**2-2/x**3)
j = mp.quad(phi,[0,0.2,1,2,mp.inf])
vals = [mp.quad(lambda x: x**n*phidd(x),[0,0.2,1,2,mp.inf])/mp.gamma(n+2) for n in range(3)]
assert abs(vals[0]) < mp.mpf('1e-35')
assert abs(vals[1]) < mp.mpf('1e-35')
assert abs(vals[2]-j/3) < mp.mpf('1e-35')
print("analytic all-orders control", vals)

# Exact tail expression and sharp asymptotic coefficient, independently quadrature.
for n,alpha,beta,gamma in [(0,0,0,0),(0,0,1,0),(0,-1,1,0),(1,3,2,1),(2,2,1,0)]:
    d = mp.mpf(2*n+3+alpha-beta)
    e = mp.mpf(3+beta+gamma)
    const = mp.gamma(e+d)/(d*mp.gamma(n+mp.mpf("1.5")))
    for T in [100,1000]:
        # Integrate z gamma law against incomplete gamma r integral.
        exact = mp.quad(lambda z: z**(e-1)*mp.exp(-z)*mp.gammainc(d/2,0,(z/T)**2),
                        [0,1,5,20,50,mp.inf])/(2*mp.gamma(n+mp.mpf("1.5")))
        approx = const*T**(-d)
        error_bound = mp.gamma(e+d+2)/((d+2)*mp.gamma(n+mp.mpf("1.5")))*T**(-d-2)
        assert exact <= approx and approx-exact <= error_bound
    print("tail", n, alpha, beta, gamma, "exponent", d, "constant", const)
print("all D348 hostile controls passed")

# Stationary square plus protected constraints, rational light-invariant family.
for M in range(7):
    c0,c1,c2=s.symbols("c0 c1 c2")
    p=v**3+c2*v**2+c1*v+c0
    w=v**(M+1)*(1-v)**2
    p=p.subs(s.solve([s.integrate(s.expand(w*v**k*p),(v,0,1)) for k in range(3)],(c0,c1,c2)))
    vals=[]
    for n in range(3):
        q=(n+5)*v-2*n+s.Rational(n*(2*n+1),2*(n+4))/v
        wn=v**(n+1)*(1-v)**2
        vals.append(s.integrate(s.expand(wn*v**M*p*q),(v,0,1))/s.integrate(wn,(v,0,1)))
    assert vals[:2]==[0,0] and vals[2]>0
    if M==0:
        assert p==v**3-s.Rational(4,3)*v**2+v/2-s.Rational(1,21)
        assert vals[2]==s.Rational(1,252)
    print("stationary rational", M, vals)
# General integration-by-parts stationary profile.
x=s.symbols("x",positive=True)
for n in range(3):
    q=s.expand(x**n*(x-2*n+s.Rational(n*(2*n+1),2)/x))
    got=-s.diff(q,x,3)/s.factorial(n+1)
    assert got==([0,0,-1][n])
print("stationary analytic and rational controls passed")
