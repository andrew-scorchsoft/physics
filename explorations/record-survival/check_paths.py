"""Independent checks on D176. Run with SymPy and NumPy, no data files."""

from fractions import Fraction

import sympy as sp
import numpy as np


def certificate(d, k, z):
    """det(y I - Q) where Q is the symmetric block on group-constant vectors."""
    m = d - k
    x = 2 * (d - 1) * z / (1 + z**2)
    y = (d - 1) * (1 - z**2) / (1 + z**2)
    a, b = 1 + x/k, 1 - x/m                # populations multiplied by d
    c = sp.sqrt(k*m*a*b)
    block = sp.Matrix([[(k - 1)*a, c], [c, (m - 1)*b]])
    return a, b, sp.factor((y * sp.eye(2) - block).det())


def exact_tests():
    z = sp.Symbol('z')
    for d in range(2, 6):
        for k in range(1, d):
            _, _, det = certificate(d, k, z)
            # z in [0,1]. Test a superset of the feasible interval.
            if d == 2:
                assert det == 0
                continue
            poly = sp.Poly(sp.cancel(det * (1 + z**2)**2 / z**2), z)
            a, b, c = poly.all_coeffs()
            # Positive leading coefficient and non-positive discriminant
            # guarantee a global minimum >= 0. Locate all real zeros.
            assert a > 0 and b**2 <= 4*a*c
            if b**2 == 4*a*c:
                root = -b / (2*a)
                assert root < 0 or (root == 1 and k == 1)
            print(f'd={d}, k={k}: reduced determinant {poly.as_expr()}')

    n = sp.Symbol('n', nonnegative=True)
    a, b, det = certificate(6 + n, 2, sp.Rational(1, 4))
    assert sp.cancel(2*a + (4+n)*b - (6+n)) == 0
    # All numerators and denominators have positive coefficients in n = d-6.
    for expr in (a-1, 1-b, b, -det):
        for part in sp.fraction(sp.cancel(expr)):
            assert all(c > 0 for c in sp.Poly(part, n).all_coeffs())
    print(f'd=6+n, k=2, P=8/17: determinant {det}')


def branch_tests():
    """Check the extra closed rule in PATHS-BLIND at and around every switch."""
    def branch(d, k, s):
        # Twice the unnormalised root is (A + sqrt(B))/C in integers.
        l = d - k
        u, v = s.as_integer_ratio()
        C = d * v * k * l
        a, b = (v*k + u*d)*l, (v*l - u*d)*k
        A = C - a - b
        assert a >= 0 and b >= 0
        return A, A*A + 4*(d - 1)*a*b, C

    def compare(h, b, g):
        # Exact sign of h + sqrt(b) - sqrt(g).
        if h < 0:
            return -compare(-h, g, b)
        gap = g - h*h - b
        if gap < 0:
            return 1
        diff = 4*h*h*b - gap*gap
        return (diff > 0) - (diff < 0)

    tests = 0
    for d in range(2, 51):
        switch = Fraction(d*d, 2*(d*d + d - 1))
        step = Fraction(1, 10**6*d)
        points = {Fraction(k, d) for k in range(d)}
        if d >= 4 and d % 2 == 0:
            points.add(switch)
        for point in sorted(points):
            for s in (point - step, point, point + step):
                if not 0 <= s <= 1 - Fraction(1, d):
                    continue
                last = int(d*(1-s))
                k = min(d//2, last)
                crossing = d >= 4 and d % 2 == 0
                if crossing and switch < s <= Fraction(1, 2):
                    k -= 1
                A, B, C = branch(d, k, s)
                for j in range(1, min(d-1, last) + 1):
                    E, F, G = branch(d, j, s)
                    sign = compare(A*G - E*C, B*G*G, F*C*C)
                    assert sign >= 0
                    if crossing and switch == s and j == d//2 - 1:
                        assert sign == 0
                    tests += 1
    print(f'{tests} exact branch comparisons at and around switches')


def direct_tests():
    """Probe the proposed envelope using full matrices, including mixed states."""
    rng = np.random.default_rng(176)
    tests = multiple = 0
    tol = 1e-10
    for d in range(2, 13):
        u = np.full(d, 1/d)
        for i in range(100):
            p = rng.dirichlet(np.full(d, (0.1, 1, 20)[i % 3]))
            if i % 5 == 0:  # missing paths
                p[i % (d-1) + 1:] = 0
                p /= p.sum()
            elif i % 5 == 1:  # ties
                p[1:] = (1 - u[0]) * p[1:] / p[1:].sum()
                p[0] = u[0]
            elif i % 5 == 2:
                p = u
            tv = np.linalg.norm(p - u, 1) / 2
            top = 0
            for k in range(1, d):
                m = d - k
                if tv > m/d + tol:
                    continue
                q = np.array([1/d + tv/k]*k + [max(0, 1/d - tv/m)]*m)
                amp = np.sqrt(q)
                trial = np.outer(amp, amp) - np.diag(q)
                top = max(top, np.linalg.norm(trial, 'nuc') / 2)
            for rank in (1, 2, d):
                z = rng.normal(size=(d, rank)) + 1j*rng.normal(size=(d, rank))
                z *= (np.sqrt(p) / np.linalg.norm(z, axis=1))[:, None]
                rho = z @ z.conj().T
                off = rho - np.diag(p)
                eig = np.linalg.eigvalsh(off)
                wave = abs(eig).sum() / 2
                assert wave <= top + tol
                if d <= 5:
                    assert tv**2 + wave**2 <= (1 - 1/d)**2 + tol
                multiple += int((eig > tol).sum() > 1)
                tests += 1
    assert multiple > 0
    print(f'{tests} full matrices checked, {multiple} with multiple positive eigenvalues')


if __name__ == '__main__':
    exact_tests()
    direct_tests()
    branch_tests()
