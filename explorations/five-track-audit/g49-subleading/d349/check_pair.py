"""Algebraic checks of PAIR.md. No input from the on-shell disk amplitude."""
import sympy as S


def zero(expr):
    assert S.cancel(expr) == 0, expr


y, z, u, A, t, a, w = S.symbols('y z u A t a w')
x = (-1, 0, 1)


def coefficient(i, j, pos):
    """Coefficient of (e_i.k_j)(e_{i+1}.e_{i+2}), cyclic indices."""
    return (S.prod(pos - v for v in x) /
            ((pos - x[i]) * (pos - x[j]) * (x[(i+1) % 3] - x[(i+2) % 3])))


for i in range(3):
    for j in range(3):
        zero(coefficient(i, j, y) + coefficient(2-i, 2-j, -y))
# An individual interior PCO need not give the same cancellation at fixed y.
assert S.simplify((coefficient(0, 1, y) + coefficient(2, 1, y))
                  .subs(y, S.I/S.sqrt(3))) != 0


def symmetric(v):
    return (v-1)/(v+1)


for eps in (-1, 1):
    zero(symmetric((1+eps*S.I*S.sqrt(3))/2) - eps*S.I/S.sqrt(3))

# SWY B.1 in the local zero and infinity charts.
f1 = 2*w/(2*a+w)
f3 = (w-2*a)/(2*w)


def jet(mapping, value, derivative):
    mapping = S.cancel(mapping)
    zero(mapping.subs(w, 0) - value)
    zero(mapping.diff(w).subs(w, 0) - derivative)


jet(symmetric(f1), -1, 2/a)
jet(symmetric(f3), 1, 2/a)
print('Cubic reflection, PCO images and local weights agree.')


def plumb(v):
    return (A*v-1)/(v-A)


# Signed derivatives from composing the cubic coordinates directly.
gap = 1-A**2
jet(1-A/plumb(f1), gap, A*gap/a)
jet(1-A/f3, 1, A/a)
jet(A*plumb(f3), A**2, A*gap/a)
jet(A*plumb(f1), 1, gap/(A*a))

# Check the eigenvalue before taking its logarithm. u is sqrt(x).
for xx, rx, r1 in ((gap, A*gap/a, A/a), (A**2, A*gap/a, gap/(A*a))):
    zero(4*xx/rx - 4/r1)
    zero(4/r1 * (1-xx) - 4*a*A)
zero((1-u**2)/(1+u)**2 - (1-u)/(1+u))
At = (1-t)/(1+t)
zero((1+At)/(1-At) - 1/t)
zero(4*a*At/(1+At)**2 - a*(1-t**2))
zero(At - S.Rational(12, 13) - (1-25*t)/(13*(1+t)))
zero(4/(1+u)**2 - 1 - (1-u)*(3+u)/(1+u)**2)
assert S.Rational(12, 13)*S.Rational(5, 2) > 1
# Mixed and D3 plumbing limits, t = v^2 for a regular mixed root.
v = S.symbols('v')
um = 2*v/(1+v**2)
zero(1-At.subs(t, v**2)**2 - um**2)
zero((4*a*At.subs(t, v**2)/(1+um)**2).subs(v, 0) - 4*a)
zero((4*a*At/(1+At)**2).subs(t, 0) - a)
print('Both plumbing maps, damping lower bound and endpoint factors agree.')
