"""Local NS ground sewing. Run with Python and SymPy, see BPZ.md."""

from itertools import combinations
from sympy import Matrix, Rational, eye, symbols, diff, factor

z, u, v, y, t, x, r = symbols("z u v y t x r", nonzero=True)


def ccc(a, b, c):
    return (a-b)*(a-c)*(b-c)  # SWY A.31


# c_t = t^2 c(-1/t), so c_t dc_t = t^2 c dc at -1/t.
assert factor(t**2*diff(ccc(0, x, -1/t), x).subs(x, 0)) == -1
assert factor(t**2*diff(ccc(0, -1/t, x), x).subs(x, -1/t)) == -1

# (5.5) parity weight times vertex relabelling in CP order 0, infinity.
for first in (0, 1):
    swapped = 1 - first
    assert ((-1)**first - (-1)**swapped)/2 == (-1)**first

# The common normal contractions and eta-xi contraction.
a_squared = -1/(2*r)  # r is alpha prime
matter = (-a_squared)*(-r/2)
ghost = -Rational(1, 4)*(-1)  # moving c(y) past eta(v)
assert factor(diff(1/(v-y), y)-1/(y-v)**2) == 0
assert matter == -ghost == -Rational(1, 4)

# Basis of differentials = (dl, dt, dv, dy, ds_0, ds_infty).
L, T, V, Y, A, B = [eye(6).row(i) for i in range(6)]
nil = 0*L
# Each row is a c functional on (1,x,x^2) and the antighost tangents.
def simple(w, dw):
    return (Matrix([[1, w, w**2]]), dw)


c0, dc0 = simple(0, nil), (Matrix([[0, 1, 0]]), A)
ci, dci = (Matrix([[0, 0, 1]]), nil), (Matrix([[0, -1, 0]]), B)
cz, cu, cv, cy = simple(z, z*L), simple(u, u*T), simple(v, V), simple(y, Y)
ends = ([c0, dc0, ci], [c0, ci, dci])


def wick(rows, directions):
    # Remove c's from the rightmost b action to the leftmost one, with
    # their actual permutation signs. The final three c's give -det.
    if not directions:
        return -Matrix.vstack(*(h for h, _ in rows)).det()
    result = 0
    for i, (_, tangent) in enumerate(rows):
        coefficient = tangent[directions[-1]]
        if coefficient != 0:
            result += (-1)**i * coefficient * wick(rows[:i]+rows[i+1:], directions[:-1])
    return result


def wedge(directions, *rows):
    return Matrix.vstack(*rows)[:, list(directions)].det()


M = (z+u)/(z-u)
dG = (y*V-v*Y)/(y-v)**2
R = (z-u)**2/(z*u)
dlogR = (z*diff(R, z)*L + u*diff(R, u)*T)/R
assert all(factor(x) == 0 for x in dlogR-M*(L-T))
values = {}
for cols in combinations(range(6), 3):
    both = []
    for end, scale in zip(ends, (A, -B)):
        rows = [cz, *end, cu]
        raw = y*wick(rows+[cv], cols) - v*wick(rows+[cy], cols)
        form = M*raw/(z*u*(y-v)**2)
        assert factor(form-M*wedge(cols, L-scale, T-scale, dG)) == 0
        both.append(form)
    values[cols] = factor(both[0]-both[1])
    assert factor(values[cols]-wedge(cols, A+B, dlogR, dG)) == 0
    if max(cols) < 4:
        assert values[cols] == 0
assert values[0, 2, 4] != 0  # a varying radius can give a term

# Pull back y=u, dy=u dt. In either placement the third slot can then
# use (dv - v scale), and each fixed-radii piece gives the D350 kernel.
for scale in (A, -B):
    for cols in combinations((0, 1, 2, 4, 5), 3):
        attached = M*wedge(cols, L-scale, T-scale, u*V-u*v*T)/(u-v)**2
        direct = M*wedge(cols, L-scale, T-scale, u*(V-v*scale))/(u-v)**2
        assert factor(attached-direct) == 0
        if cols == (0, 1, 2):
            assert factor(attached/(z*u)-(1+u/z)/((z-u)*(u-v)**2)) == 0
print("BPZ triples, 2 placements x 20 Wick components, radius and PCO pullbacks pass")
