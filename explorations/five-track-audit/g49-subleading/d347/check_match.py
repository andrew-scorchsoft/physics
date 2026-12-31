"""Stationary residual coupling and regularity tests, not a vertex generator."""
import sympy as s
k = s.Matrix(s.symbols("k0:4", real=True))
k2 = k.dot(k)
eps, b, t0, u0, L = s.symbols("eps b t0 u0 L", positive=True)
J = s.Matrix([[0, 1], [-1, 0]])
F = s.diag(J, -J)
def matrix(name):
    return s.Matrix(4, 4, s.symbols(name+"0:16"))
H2 = matrix("h")
T, U = matrix("t"), matrix("u")
H = b*F+b**2*H2
# Smooth Gaussian removal and a quartic cutoff have the same origin derivative.
for p in (1, 2):
    residual = H*k*s.exp(-L*k2-(k2/eps**2)**p)
    assert residual.jacobian(k).subs(dict.fromkeys(k,0)) == H
assert (k.dot(F*k)).expand()==0
def pair(M):
    return s.expand(s.trace(M.T * H))
def ratio(M):
    return pair(M).coeff(b,2)/pair(M).coeff(b,1)
t = t0*F+b*(T+T.T)
u = u0*F+b*(U+U.T)
assert s.cancel(ratio(t)-ratio(u)) == 0
assert s.cancel(ratio(t+b*F)-ratio(u)) == 1/t0
q = s.symbols("q",positive=True)
for power, expected in [(-3,1), (-2,2),(-1,3)]:
    assert s.integrate(q**(3+power),(q,0,2*eps))==(2*eps)**expected/expected
print("Two origin tests pass; ratio independent of H2 and symmetric shifts.")
print("Unmatched skew variation shifts the ratio by 1/t0.")
