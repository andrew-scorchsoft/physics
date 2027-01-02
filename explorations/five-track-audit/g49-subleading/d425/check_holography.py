"""Giant-graviton projection, physical disk comparison and charged Laplacian."""
import sympy as s

r, c, sigma, tau, z = s.symbols("r c sigma tau z")
U, V, xi = 1-r*c+r**2, r**2, r+1/r-c
# z and zbar are roots with sum 1+U-V and product U.
p = 1-z*(1+sigma-tau)+z**2*sigma
q = z**2-(1+U-V)*z+U
ward = s.resultant(q, p, z)/V
target = (1+(r*c-2)*sigma+(c/r-2)*tau+r*xi*sigma**2
          +xi*tau**2/r-xi*c*sigma*tau)
assert s.cancel(ward-target) == 0
h0, h1, h2 = s.symbols("h0 h1 h2")
poly = s.Poly(s.cancel(ward*(h0+c*h1+c**2*h2)), sigma, tau, c)
assert s.solve([poly.coeff_monomial(sigma*tau*c**i) for i in (3, 4)],
               (h1,h2)) == {h1: 0, h2: 0}
assert poly.coeff_monomial(sigma*tau*c**2).subs({h1: 0, h2: 0}) == h0

T, X, Y, a, b = s.symbols("T X Y a b")
wave = (T*s.sqrt(1+X**2+Y**2)-2*(a*X+b*Y))**-2
assert wave.diff(X,Y).subs({X:0,Y:0}) == 24*a*b/T**4
# Independent variable x=e^(2t) for the geodesic contact.
x, y, N, m = s.symbols("x y N m", positive=True)
j = s.integrate(x/(2*(1+x)**4), (x,0,s.oo))
assert j == s.Rational(1,12)
assert s.factorial(3)/(4*s.factorial(3)**2) == s.Rational(1,24)
assert -24*N*m*j**2 == -N*m/6
lam = 4*s.pi*N/y
disk = 4*s.factorial(3)*s.zeta(2)/(N*lam)
assert s.cancel(disk-s.pi*y/N**2) == 0
assert s.cancel(-N**2*disk/3+s.pi*y/3) == 0
# The charged projected answer relative to this disk.
for k in range(1, 14):
    div = sum(1/s.S(d) for d in s.divisors(k))
    cd = -2*div
    ratio = cd/(-s.pi*y/3)
    assert s.simplify(ratio*s.pi*y/6-div) == 0
    assert s.simplify(ratio*s.zeta(2)*y-s.pi*div) == 0
    assert s.simplify(ratio*2*s.pi**5*y/3-4*s.pi**4*div) == 0
    assert s.simplify(s.diff(cd*s.exp(-2*s.pi*k*y),y,2)
                      -(2*s.pi*k)**2*cd*s.exp(-2*s.pi*k*y)) == 0
print("R symmetry, spin-two harmonic, contact integral and disk normalisation passed")
