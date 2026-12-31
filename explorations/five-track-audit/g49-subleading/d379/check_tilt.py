"""D379. Exact p10 pole representatives, displacement, tilt and normalisation.

Run with python -B check_tilt.py. The assumptions connecting this restricted
rational problem to a physical amplitude are stated separately in TILT.md.
"""
from functools import lru_cache
from itertools import combinations, product
from math import prod
from pathlib import Path
import sys

import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "d375"))
from check_soft10 import project, T, br

a, b = 4, 5
opens = tuple(range(4))
X = [(0, 1, a)] * 2 + [(1, 2, a)] * 2
photons = [(0, 1, a)] * 4
charts = [
    ([(2, -1), (3, 1), (-1, 4)], [(2, 2), (-1, 2), (3, -2)]),
    ([(-1, 3), (4, -2), (2, 5)], [(1, 4), (2, 1), (-2, 3)]),
    ([(-4, -2), (-2, 1), (4, 1)], [(-1, -2), (-4, 2), (-3, 2)]),
    ([(-1, -3), (1, -4), (1, -1)], [(2, 4), (4, -4), (0, 3)]),
    ([(-1, 4), (3, -2), (-2, 4)], [(3, 2), (3, -4), (-4, -2)]),
    ([(1, -3), (-3, 2), (-4, 4)], [(2, -3), (4, 2), (-4, 1)]),
]


def chart(data, t):
    # t=None turns off both soft spinors. Otherwise p0=t L_a D_b.
    L = [(0, 0) if t is None else (1, 0)] + data[0] + [(1, 0), (0, 1)]
    D = [(0, 0)] + data[1]
    D.extend(tuple(-sum(L[r][i] * D[r][j] for r in opens) for j in range(2))
             for i in range(2))
    if t is not None:
        D[0] = tuple(t * x for x in D[b])
        D[a] = tuple(x - y for x, y in zip(D[a], D[0]))
    assert s.Matrix(L).T * s.Matrix(D) == s.zeros(2)
    assert br(L, 0, a) == br(D, 0, b) == 0
    return L, D


def qm(L, D, triple, out):
    # Single flavour, coefficient of the ordered output in delta^2(Q) M.
    return sum((-1)**(i+j) * br(D, *[k for k in triple if k != r])
               * br(L, *[k for k in out if k != r])
               for i, r in enumerate(triple) for j, u in enumerate(out) if r == u)


def polariser(L, D, out):
    assert out[0] == out[1] and out[2] == out[3]

    @lru_cache(None)
    def q(triple, n):
        return qm(L, D, triple, out[n])

    def W(*triples):
        # Average all 24 assignments, 4 copies of each pair selection.
        return sum(prod(q(m, 0 if j in pair else 2) for j, m in enumerate(triples))
                   for pair in combinations(opens, 2)) / s.Integer(6)
    return W


def c_terms(L, D, out):
    # Separate numerator and denominator for the four B22 x F4 channels.
    W = polariser(L, D, out)
    for d in opens:
        m = tuple(i for i in opens if i != d)
        n = (a, b, d)
        num = br(D, d, a)**2 * br(L, b, d)**2 * W(m, m, n, n)
        den = sum(br(D, i, j) * br(L, i, j) for i, j in combinations(m, 2))
        yield num, den


def A(L, D, out, *, open_residue=None, clear_bulk=False):
    """The B14 completion. Optionally multiply by [xb] or [ba]^2 on a pole."""
    W = polariser(L, D, out)
    q = lambda i, j: br(D, i, j)
    h = lambda i, j: br(L, i, j)
    total = 0

    def fraction(x, num):
        if open_residue is not None:
            return num if open_residue == x else 0
        if q(x, b) == 0:
            # Only on the displacement and tilt fixture. With b empty and
            # theta_0^2, at least two non-0 entries supply [0b]^2.
            assert x == 0 and sum(0 in v for v in out) == 2
            assert all(b not in v for v in out) and num == 0
            return 0
        return num / q(x, b)

    for i, j in combinations(opens, 2):
        k, l = [r for r in opens if r not in (i, j)]
        for x, y in [(i, j), (j, i)]:
            Xb = (x, b, a)
            total += fraction(x, h(x, b) * q(y, a)**2 * q(k, l)**2
                              * W(Xb, Xb, Xb, Xb))
        for x, y in [(k, l), (l, k)]:
            Xb, R, V = (x, b, a), (x, b, y), (x, a, y)
            total += fraction(x, h(x, b) * q(i, a)**2 * q(j, a)**2
                              * W(Xb, Xb, R, R))
            if open_residue is not None:
                continue
            for u, v in [(i, j), (j, i)]:
                I, J, U = (u, b, a), (v, b, a), (x, u, a)
                corr = q(v, a)**2 * (2*q(x, y)*W(I, I, Xb, V) + q(x, b)*W(I, I, V, V))
                corr += 2*q(b, a)*q(v, a)*(2*q(x, y)*W(I, U, J, V) + q(v, b)*W(I, U, V, V))
                total -= h(x, b)*corr/2
    return total if clear_bulk else total / q(b, a)**2


def Abar(L, D, out):
    # Hodge-complement signs are +1 for X and the photon row (equal pairs).
    def swap(v):
        return v[:4] + [v[b], v[a]]
    assert all(a in o and b not in o for o in out)
    complement = [tuple(i for i in opens if i not in o) + (a,) for o in out]
    return A(swap(D), swap(L), complement)


def numerator_row(data, t):
    L, D = chart(data, t)
    if t is None:
        assert all(br(L, i, j)*br(D, i, j) for i, j in combinations(range(1, 6), 2))
    poles = list(c_terms(L, D, X))
    values = project(L, D, X) + [A(L, D, X), Abar(L, D, X)]
    values.extend(n for n, d in poles)
    values.extend(d for n, d in poles)
    return s.Matrix([values])


def soft_row(p, dp=None):
    # Quotient rule only at t=0. No regularity assumed at the sample nodes.
    row = list((p if dp is None else dp)[:5])
    val = 0
    for i in range(5, 9):
        n, d = p[i], p[i+4]
        assert d
        val += n/d if dp is None else (dp[i]*d-n*dp[i+4])/d**2
    return row + [val]


def tests(data):
    # Every square bracket is affine in t (the moving dotted spinors are
    # parallel shifts). A's denominators are constant after the x=0 removal.
    # The separate polynomials have degree <=8, including the corrections.
    points = list(range(9))
    weights = s.finite_diff_weights(1, points, 0)[1][-1]
    samples = s.Matrix.vstack(*(numerator_row(data, t) for t in points))
    derivative = s.Matrix([weights]) * samples
    leading = soft_row(numerator_row(data, None))
    assert soft_row(samples[0, :]) == leading
    return leading, soft_row(samples[0, :], derivative)


def check_rank():
    rows = [row for data in charts for row in tests(data)]
    mat = s.Matrix(rows)
    assert mat[:6, :] == s.Matrix([
        [-93533184,63903744,62161920,-2924544,-1810176,-1036032],
        [-70898688,902780928,-272044800,-12734400,-11661504,586368],
        [1583572032,-14999738112,687288240,310699854,291379626,-11454804],
        [-70649048664,-242624234736,193240670760,-1916796546,1291510944,252203364],
        [13944913920,3612672000,-10910269440,-6021120,219168768,181837824],
        [18304204800,-2986475520,-12776816640,1270857728,221777920,-412045312],
    ])
    v = s.Matrix([-2, 13, 16, 320, 320, 480])/480
    assert mat[::2, :].rank() == 3
    assert mat[:6, :].rank() == 5 and mat*v == s.zeros(len(rows), 1)
    assert mat[:6, :3].rank() == 3
    # No nonzero B22-only source, even with arbitrary local repair.
    assert mat[:6, [0, 1, 2, 5]].rank() == 4
    Hstu = -7680
    assert (T*v[:3, :])[0] == -6*Hstu
    print("First six rows", mat[:6, :])
    print("Kernel", v.T, "ordered local response / Hstu", (T*v[:3, :])[0]/Hstu)


def lower_P(D):
    ans = 0
    for i, j in combinations(opens, 2):
        k, l = [u for u in opens if u not in (i, j)]
        ans += br(D, i, a)**2*br(D, j, a)**2*br(D, k, l)**2
    return ans


def solve_angles(D):
    # D0 and D1 are the coordinate vectors.
    L = [(0, 0)]*2 + [(2, 3), (4, -5), (1, 2), (-2, 1)]
    for i in (0, 1):
        L[i] = tuple(-sum(L[r][k]*D[r][i] for r in range(2, 6)) for k in (0, 1))
    assert s.Matrix(L).T*s.Matrix(D) == s.zeros(2)
    return L


def check_residues():
    # Exact checks on the two chiral divisors with independent spinor recoil.
    fixed = [(1, 0), (0, 1), (2, -3), (3, 1), (-1, 4)]
    c = 3
    x = 1
    D = fixed + [tuple(c*y for y in fixed[x])]
    L = solve_angles(D)
    expected = br(L, x, b)*c**2*lower_P(D)*br(L, 0, a)**4
    assert expected != 0 and A(L, D, photons, open_residue=x) == expected
    # Bulk pole, b bottom, a top. Multiply A by [ba]^2, then take its jet.
    z = s.Symbol("z")
    D = fixed + [(c*fixed[a][0]+z, c*fixed[a][1])]
    L = solve_angles(D)
    cleared = A(L, D, photons, clear_bulk=True)
    assert cleared.subs(z, 0) == 0
    expected = -br(D, 0, a)*br(L, a, b)*c**2*lower_P(D)*br(L, 0, 1)**4
    assert expected.subs(z, 0) and s.diff(cleared, z).subs(z, 0) == expected.subs(z, 0)
    # Generic B22 pole: I=d+a+b, -I=1+2+3, normalized photon product.
    L = [(2, -1), (1, 0), (0, 1), (3, 5), (1, 0), (0, 1), (2, 3)]
    D = [(3, -2), None, None, (2, 1), None, None, (4, -1)]
    for i in (0, 1):
        D[4+i] = tuple(L[6][i]*D[6][j]-L[0][i]*D[0][j] for j in (0, 1))
        D[1+i] = tuple(-L[6][i]*D[6][j]-L[3][i]*D[3][j] for j in (0, 1))
    assert s.Matrix(L[:6]).T*s.Matrix(D[:6]) == s.zeros(2)
    num, den = next(c_terms(L, D, photons))
    lower = br(L, 0, a)**4*br(D, 0, a)**2*br(D, 6, a)**2
    hard = br(L, 6, 1)**2*br(D, 2, 3)**2
    assert den == 0 and num == lower*hard != 0
    print("Open, bulk and B22 photon residues agree with their lower factors.")


def check_maxwell():
    # D378's external-leg operators, with each pole stripped by s=-l^2.
    g = s.diag(-1, 1, 1, 1)

    def k(L, D):
        u, v = L
        x, y = D
        return s.Matrix([u*x+v*y, u*y+v*x, (v*x-u*y)/s.I, u*x-v*y])/2

    def B(x, y):
        return x[0]*y[1]-x[1]*y[0]

    def dual(f):
        return g*s.Matrix(4, 4, lambda m, n: sum(s.LeviCivita(m, n, r, w)*f[r, w]/2
                          for r, w in product(range(4), repeat=2)))*g

    Ld, La = s.Matrix([1, 2]), s.Matrix([2, -3])
    Dd, Da = s.Matrix([3, -1]), s.Matrix([5, -3])
    c, z = 3, 2
    Lb, Db = (c*La-Ld)/z, z*Dd
    p = k(Ld, Dd)
    q = p+k(Lb, Db)
    I = q+k(La, Da)
    assert q == k(c*La, Dd) and I == k(La, Da+c*Dd)
    e = s.sqrt(2)*k(Ld, Da)/B(Dd, Da)
    f = p*e.T-e*p.T
    assert (dual(f)-s.I*f).applyfunc(s.expand) == s.zeros(4)
    first = (dual(f)+s.I*f)*g*q
    f2 = q*first.T-first*q.T
    assert (dual(f2)+s.I*f2).applyfunc(s.expand) == s.zeros(4)
    last = (dual(f2)-s.I*f2)*g*I
    endpoint = s.sqrt(2)*k(La, Dd)/B(Da+c*Dd, Dd)
    t = B(Ld, La)*B(Dd, Da)
    r = B(La, Lb)*B(Da, Db)
    N = B(Ld, La)**4*B(Dd, Da)**2*B(Da+c*Dd, Da)**2
    assert r == -t and N/(r*t) == -c**2*t**2
    assert (last-endpoint*c**2*t**2).applyfunc(s.expand) == s.zeros(4, 1)
    print("Nested Maxwell residue / [N/(s t)]", -1)


def check_units():
    pi = s.pi
    y, x, k = s.symbols("y x k", positive=True)
    lam = 4*pi**3
    fD = 16*pi**3*s.zeta(3)*y**s.Rational(3, 2)
    bD = s.zeta(3)*y**s.Rational(3, 2)/8
    assert lam*bD == fD/32
    assert y**2*s.diff(fD, y, 2) == 24*lam*bD
    f, beta = s.symbols("f beta")
    residual = -lam*(beta-f*bD/fD)
    assert s.simplify(s.Rational(3, 4)*f-24*residual-24*lam*beta) == 0
    q = s.exp(2*pi*k*(s.I*x-y))
    Ahalf, Bone = s.symbols("Ahalf Bone")
    wave = q*(1+Ahalf/s.sqrt(y)+Bone/y)
    lap = y**2*(s.diff(wave, x, 2)+s.diff(wave, y, 2))
    assert s.simplify(lap/q - (2*pi*k*s.sqrt(y)+3/(4*s.sqrt(y)))*Ahalf
                      - (4*pi*k+2/y)*Bone) == 0
    assert 32*pi**4/(24*lam)*4*pi*k*(3/(16*pi*k)) == pi/4
    two_loop = 16*pi**5/(3*s.sqrt(y))
    assert s.simplify(y**2*s.diff(two_loop,y,2)/(24*lam)-pi**2/(24*s.sqrt(y))) == 0
    print("H=4K, disk ratio", s.simplify(lam*bD/fD), "source prefactor", 24*lam)


if __name__ == "__main__":
    check_residues()
    check_maxwell()
    check_units()
    check_rank()
