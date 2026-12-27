"""Exact identities and independent model checks for nesting.md. Python + SymPy."""
from fractions import Fraction as Q
from math import cos, sin, pi, exp, sqrt
import sympy as sp


def identities():
    x, r, A, F, d = sp.symbols("x r A F d", positive=True)
    s = 1 - 3/(x*x+x+1)
    assert sp.cancel(s*(x+1)*(x*x+x+1)/(x+2) - (x*x-1)) == 0
    assert sp.factor((x*x-1) - 2*s) == (x-1)**2*(x*x+3*x+3)/(x*x+x+1)
    # Differentiate the expansion directly with U = -sqrt(Gamma^2-1+F/r).
    theta = 2*(A-sp.sqrt(A**2-1+(r + d*(x-r))/x))/x
    assert sp.simplify(A*theta.diff(x).subs(x, r) - (1-d)/r**2) == 0
    # H'=R_x-F_x at the root, using shell F as coordinate and t_s derivative d.
    R = (Q(9, 4)*x*(Q(2, 3)*F+d*(x-F))**2)**sp.Rational(1, 3)
    assert sp.simplify(R.diff(x).subs(x, F) - 1 - (d-Q(2, 3))) == 0


def step_examples():
    # Integrate constant shells exactly. Smooth profiles approach these data.
    for ratio in [Q(2), Q(11, 10), Q(101, 100), Q(1001, 1000)]:
        h_mid = 3 / (1+ratio+ratio**2)
        s = (1-h_mid)/ratio
        left, right = 1-s, (1-s)/ratio**2
        assert left > h_mid > right
        step3 = 1 + (3*(ratio-1)-right*(ratio**3-1))/(left-right)
        assert 1 < step3 < ratio**3
        assert 1 + (left*(step3-1)+right*(ratio**3-step3))/3 == ratio
        print("Geometric ratio", float(ratio), "limiting weighted fraction",
              float(s/(ratio**2-1)))
        assert s/(ratio**2-1) < Q(1, 2)


def roots():
    # Independent bisection on the perturbation, avoiding cancellation in F-r.
    # The smooth step here is a normalised integral of a flat bump in closed form.
    def S(x):
        if x <= 1:
            return 0.
        if x >= 2:
            return 1.
        a, b = exp(-1/(x-1)), exp(-1/(2-x))
        return a/(a+b)

    for N in (1, 5, 19, 100):
        g = lambda x: -cos((2*N+1)*pi*S(x))
        stable = []
        grid = [1 + i/10000 for i in range(10001)]
        for a, b in zip(grid, grid[1:]):
            if g(a) <= 0 or g(b) > 0:
                continue
            for _ in range(40):
                c = (a+b)/2
                if g(c) > 0:
                    a = c
                else:
                    b = c
            stable.append((a+b)/2)
        assert len(stable) == N
        assert sum(r*r for r in stable) > N
        print("Stable inner crossings", N, "summed radii squared", sum(r*r for r in stable))
    # The infinite construction must be checked using log magnitudes.
    for k in range(1, 51):
        z = 1/(k*pi)
        assert abs(sin(1/z)) < 5e-14
        assert (cos(1/z)>0) == (k % 2 == 0)


def time_limit(n):
    # Exact integrals on the unsmoothed sawtooth, total mass coordinate B=1.
    # The omitted ends provide the regular core and the outer trapped layer.
    eps, eta = Q(1, n), Q(1, n)
    d = (1-2*eps)/n
    rise = d*eta
    L = Q(2, 3)*(d-rise)
    assert 0 < L < Q(2, 3)*eps
    a = [eps+i*d for i in range(n)]
    # Integrate the roots u(t) = a_i + rise*t/L of H=t.
    weight = L*sum(u*u+u*rise+rise**2/3 for u in a)
    count = L*n
    # Independently change variables and telescope the integrals in u.
    check = L*sum((u+rise)**3-u**3 for u in a)/(3*rise)
    assert weight == check < Q(2, 9) and count < Q(2, 3)
    print("Cells", n, "integrated count", float(count), "area", float(weight))
    return weight


if __name__ == "__main__":
    identities()
    step_examples()
    roots()
    results = [time_limit(n) for n in (10, 100, 1000, 10000)]
    assert results == sorted(results) and Q(2, 9)-results[-1] < Q(1, 5000)

