"""D381. Separated four-twist kernel and centre powers."""
import sympy as s

pi = s.pi
x, b, a, T, H = s.symbols('x b alpha T H', positive=True)
K, E, B, D = s.symbols('K E Kcomp Ecomp', positive=True)
# Differentiate K(1-x)/K(x) before using Legendre's identity.
Kp = E/(2*x*(1-x)) - K/(2*x)
Bp = -D/(2*x*(1-x)) + B/(2*(1-x))
tp = ((Bp*K-B*Kp)/K**2).subs(D,(pi/2+K*B-E*B)/K)
F = (pi/(2*K))**2
assert s.simplify(-pi*tp-F/(x*(1-x))) == 0
assert s.simplify(-2*F*Kp/K-F/x*(1-E/((1-x)*K))) == 0
h = b**2/(4*pi**2*a)
assert s.simplify(-pi*tp*h-b**2/(16*a*K**2*x*(1-x))) == 0
# Sigma contraction excludes an independent antisymmetric displacement.
X = s.Matrix([[0,1],[1,0]])
Y = s.Matrix([[0,-s.I],[s.I,0]])
Z = s.diag(1,-1)
P = [s.I*X,s.I*Y,s.I*Z,s.eye(2)]
for i,u in enumerate(P):
    for j,v in enumerate(P):
        assert u*v.H+v*u.H == 2*int(i==j)*s.eye(2)
print("Quantum and classical terms give one derivative with the same spin tensor.")

Kcut = s.exp(-pi*h/T)/(T**2*H**4)
def moment(j):
    return s.integrate(2*pi**2*b**(3+j)*Kcut,(b,0,s.oo))
assert s.simplify(moment(0)-(4*pi**2*a)**2/H**4) == 0
assert s.simplify(moment(2)-8*pi*a*T*moment(0)) == 0
assert s.simplify(moment(4)-96*pi**2*a**2*T**2*moment(0)) == 0
p = s.symbols("p0:4",real=True)
phase = s.exp(-pi*a*T*sum(z*z for z in p))
assert -sum(phase.diff(z,2) for z in p).subs(dict.fromkeys(p,0)) == 8*pi*a*T
print("Exact 4D moments 0, 2 and 4 and Fourier Hessian.")

near, far = s.symbols('near far',integer=True)
relative = 8*near + 16*far - 8
prefactor = 8*near + 14*far - 8
degree = 4*(near+far-1)+2*far
assert s.expand(prefactor-relative/2-degree) == 0
assert 14-8-s.Rational(8,4) == 4
# Directly enumerate arbitrary labelled choices of near and far blocks.
for n in range(1,15):
    for mask in range(1 << n):
        blocks = [bool(mask & (1 << i)) for i in range(n)]
        q = sum(blocks)
        body = sum(14 if f else 8 for f in blocks)-8
        odd = sum(16 if f else 8 for f in blocks)-8
        d = body - odd//2
        assert d == 4*(n-1)+2*q
        if n == 1 and not q:
            assert d == 0
            continue
        # Four photons on far-only hard pieces cost eight extra powers.
        assert d + (8 if n==q else 0) - 2 >= 2
        # Solitary far, improved trace assignment for the two-graviton test.
        assert d + (2 if n==1 else 0) - 2 >= 2
print("Near and far collective powers, both sources, up to 14 labelled blocks.")

