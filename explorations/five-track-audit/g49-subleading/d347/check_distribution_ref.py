"""Independent moment and boundary checks for DISTRIBUTION-REF.md."""
import sympy as sp
x, h, s, a, z = sp.symbols("x h s a z", positive=True)
pi = sp.pi
light = sp.diff(1/(h*h+s*s),h,4)/16
# Mellin moments, using the Beta integral of the *expanded* rational function.
num = sp.Poly(sp.cancel(light*(h*h+s*s)**5),h)
def moment(p):
    def beta(k):
        t = (k+p+3)/sp.Integer(2)
        return s**(k+p-7)*sp.gamma(t)*sp.gamma(5-t)/48
    return sp.simplify(sum(c*beta(k) for (k,), c in num.terms()))
assert moment(0) == 0
assert moment(1) == 3/(8*s**2)
assert moment(2) == 3*pi/(4*s)
# Contact mass via the h/s angular Mellin derivative of the signed integrand.
# Integrating s before h with h>H yields int h'^2 log(h') F0(h',1) dh'.
p=sp.symbols("p")
assert sp.simplify(sp.diff(moment(p).subs(s,1),p).subs(p,0)-pi/16)==0
assert 4*pi*(pi**3/2)*pi/16 == pi**5/8
print("Mellin moments and contact normalisation pass")
# Degree k light term, h^2/(h^2+(xi-i*v)^2), formal coefficient after
# replacing the two numerator contractions by their absolute majorants.
for m in range(1,5):
    k=4-m
    # integrated majorant exponent when s<h<1, including h^2 dh
    q = 2 + sp.Rational(m%2,2) - sp.Rational(3*k,2)
    assert q == [-2,-1,1,2][m-1]
    # for h<s<1 the integration in h remains convergent
    assert q+2+k > -1
    # radial tail exponents before h^2 dh, using harmonicity for m>=3
    assert -2-sp.Rational(m,2)-(2 if m>=3 else 0)-sp.Rational(3*k,2) <= -6
# The hard-source angle factor alone gives a nonzero ordinary correction.
kap4 = sp.series((pi*x/sp.tanh(pi*x))**4,x,0,7).removeO()
for n in range(4):
    leading=sp.factorial(2*n)/(sp.factorial(n)*(4*a)**n)
    ratio=(-1)**n*sp.diff(kap4*sp.exp(-x*x/(4*a)),x,2*n).subs(x,0)/leading
    assert sp.expand(ratio).coeff(a,0) == 1
    assert sp.expand(ratio).coeff(a,1) == -16*n*pi**2/3
# Tail from the second term in the massless exponential
def lap(g):
    return 4*h*sp.diff(g,h,2)+12*sp.diff(g,h)
assert sp.simplify(lap(lap(z**2/(2*h**4)))/(256*z**2)-15/(4*h**6)) == 0
print("Separate source bounds, angle coefficient and sixth-derivative tail pass")

# A radial divergence vanishing before the quartic must be transported with it.
r, eta = sp.symbols("r eta", real=True)
f = r**3*sp.exp(-h*r+sp.I*eta*r)
assert sp.simplify(sp.diff(h*r**3*f,r)/(r**2*f) - h*(6-h*r+sp.I*eta*r)) == 0
assert sp.simplify(-h*r*sp.diff(sp.exp(-a*r**2),r)*sp.exp(a*r**2) - 2*a*h*r**2) == 0
print("Untransported divergence control passes")
