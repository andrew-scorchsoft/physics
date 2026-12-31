"""Checks for GRADES.md, independent of off-shell string form factors."""
from itertools import product
from math import exp, factorial, pi, log1p

import sympy as sy
from scipy.integrate import quad


def bridge():
    # Momentum radii squared a=k^2, b=q^2. The radial measure after
    # cancelling 1/k^2 is b^2 da db/2 times (4pi)^(-5).
    for length, tube in ((1, 1), (3, 2), (0.5, 4)):
        def inner(a):
            return quad(lambda b: b*b/(a+b)*exp(-tube*b)/2, 0, float("inf"),
                        epsabs=1e-13, epsrel=1e-12)[0]*exp(-(tube+length)*a)

        integral = quad(inner, 0, float("inf"), epsabs=1e-13, epsrel=1e-12)[0]
        answer = (1/(2*length*tube**2) - 1/(length**2*tube)
                  + log1p(length/tube)/length**3)
        assert abs(integral/answer-1) < 2e-10
        print("open/closed", length, tube, answer/(4*pi)**5)


def angular():
    x, v = sy.symbols("x v", positive=True)
    expected = [x*x/6-x+1, 2*x*x/3-2*x, 2*x*x-2*x, 4*x*x, 4*x*x,
                10*x/3-6, 20*x/3, 20*x/3, sy.Integer(20)]
    bounds = [3, 5, 5, 7, 7, 5, 7, 7, 7]
    kernels = {}
    for u in range(3):
        for m in range(5-2*u):
            moments = []
            for n in range(3):
                a = 2*n-2*u-m
                if a < 0:
                    moments.append(sy.Integer(0))
                    continue
                numerator = (v*sy.sqrt(x))**(a+m)/factorial(a)
                average = sy.integrate(numerator, (v, -1, 1))/2
                moments.append(average*factorial(2*n+1)/factorial(n+1))
            k = sy.expand(moments[2]-2*moments[1]+moments[0])
            assert sy.expand(k-expected.pop(0)) == 0
            nu = min(i for (i,) in sy.Poly(k, x).monoms())
            assert 3+2*(nu+u) == bounds.pop(0)
            kernels[m, u] = k

    def gamma_integral(m, u, shift):
        return sum(coef*factorial(power+1+shift)
                   for (power,), coef in sy.Poly(kernels[m, u], x).terms())

    abcdef = [gamma_integral(*row) for row in
              ((0, 0, 0), (0, 0, 1), (1, 0, 0), (1, 0, -1), (0, 1, 0), (0, 0, -1))]
    assert [3*a for a in abcdef] == [0, 0, 0, -2, 2, 1]
    print("nine kernels, A-F", abcdef)


def saturated():
    # Total M=L=8. Overcount by imposing the aggregate charge bound,
    # independent of any further spin or flavour exclusions. Use twice Q,D,S.
    count = marginal = divergent = 0
    for n, closed, tau, b, d in product(range(3), range(9), range(-32, 4),
                                        range(0, 37, 2), range(33)):
        excess = b + 8 + 2*tau + 2*closed
        if excess < 0:
            continue
        two_q = 4*tau+b+d+24+4*n+4*closed
        two_d = -2+b-d
        two_s = 6+d
        assert two_d + two_s == 4+b
        assert two_q + two_d == 2*(3+2*n+excess)
        if two_q <= 2:
            assert two_d >= 4+4*n
        else:
            assert min(two_q, two_q+two_d) > 2
        marginal += int(two_d == 0)
        divergent += int(two_d < 0)
        count += 1
    assert divergent and marginal
    assert 2-3-2+6 == 3   # direct exterior rescaling
    print("saturated totals, marginal, formally divergent", count, marginal, divergent)


def nodes():
    # Minimum costs, excluding free kinetic terms and pure-background tadpoles
    # with a single open leg. Leaves may have more costly light dressings.
    entries = set()
    for k, l in product(range(6), range(5)):
        if not k+l:
            continue
        candidates = {"mixed": -4, "annulus": 0}
        if l or k >= 3:
            candidates["D3"] = -8
        if not k:
            candidates["DD"] = -8
            if l >= 3:
                candidates["sphere"] = -16
        for kind, base in candidates.items():
            cost = base+4*k+8*l
            assert cost > 0 or k+l == 1
            if cost <= 4 and k+l >= 2:
                entries.add((kind, k, l, cost))
    assert entries == {("D3", 3, 0, 4), ("D3", 1, 1, 4), ("mixed", 2, 0, 4)}
    print("transmitting nodes", sorted(entries))


if __name__ == "__main__":
    nodes()
    bridge()
    angular()
    saturated()
