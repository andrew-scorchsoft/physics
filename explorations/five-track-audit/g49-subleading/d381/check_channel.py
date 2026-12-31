"""D381. Exact closed-cut, Fourier source and signed shell checks."""
import sympy as sp

t, delta, h, alpha, p, s, k, q, eps, u = sp.symbols(
    't delta h alpha p s k q eps u', positive=True)
tau = 2*sp.pi
cut = sp.integrate(t*tau**2*sp.exp(-tau*t*h), (t, delta, sp.oo))
assert sp.simplify(cut * h**2 - (1+tau*delta*h)*sp.exp(-tau*delta*h)) == 0
assert sp.simplify(-k*q*eps**4 * cut.subs({delta:0,h:eps**2*u}) + k*q/u**2) == 0
longest = sp.pi*alpha/(2*delta)
P = sp.integrate(sp.exp(-p*s), (s,0,longest))
assert sp.limit(p*P,p,0) == 0
assert sp.limit(p*sp.limit(P,delta,0),p,0) == 1
assert sp.simplify(p*(P+sp.exp(-p*longest)/p)) == 1
print("Exact retained heat kernel. Pole residue 0 or 1 according to the order of limits.")

# u = |v|^2. A C4 test, with the transition contained in 1 < u < 4.
t = (u-1)/3
f = sp.expand(u*(1-126*t**5+420*t**6-540*t**7+315*t**8-70*t**9))
for j in range(5):
    assert (f-u).diff(u,j).subs(u,1) == f.diff(u,j).subs(u,4) == 0
def laplacian(F):
    return sp.expand(4*u*F.diff(u,2)+12*F.diff(u))
w = -laplacian(laplacian(f))/96
coef = [(1-j)*(-1)**j/sp.factorial(j)*sp.integrate(u**j*w,(u,1,4))
        for j in range(5)]
assert coef[:4] == [1,0,0,0] and coef[4] != 0
assert coef[4] == sp.integrate(u**2*f,(u,1,4))/2 + sp.Rational(1,8)
print("Signed shell Taylor coefficients through lambda^4",coef)

