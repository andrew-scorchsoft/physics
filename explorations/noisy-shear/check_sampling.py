"""Checks on the disc, weights and interval. Run with assertions enabled."""
from math import copysign, fsum, isclose, prod

from sampling import grid, interval, stability_scale, stable_interval


def check_disc():
    """Exact identities for the weighted Riccati estimates, including endpoints."""
    from sympy import Rational as Q, cancel, symbols
    r = symbols('r')
    S = 1 + r + r**2
    w = (1-r)/r
    # Multiply the integrated majorants by r^2 so comparison is with a constant.
    ball = r**2 * (r**-2 - r**2 + 2*r**2*4*w + r**2*(4*w)**2)/(1-r**3)
    lip = r**2 * (2*r**2 + 2*r**2*4*w)*w/(1-r**3)
    # Certificates are sums of nonnegative terms for 0 <= r <= 1.
    assert cancel((4-ball)*S - (1-r)*(2+(1-r)*(7*r+1))) == 0
    assert cancel((1-lip)*S - Q(2, 9) - (1-r)/3 - (1+6*r)*(r-Q(2, 3))**2) == 0
    assert cancel(r**2*(8*w+16*w**2)/(1-r**3) - (8*r+16*(1-r))/S) == 0
    # Negative control: the same radius and ball fail at the horizon
    # after a ten per cent enlargement of the trial frequency disc.
    assert (Q(11, 10)*cancel(ball)).subs(r, 1) > 4
    print("Weighted majorants and failing enlarged-radius comparison checked")


def check_weights():
    """Independently construct Lagrange products without Chebyshev identities."""
    count = 0
    for mode in ("real", "laplace"):
        real = mode == "real"
        for n in range(1 if real else 2, 25):
            for s in (1.02, 1.7, 2., 5.5):
                rho = 0.07
                omega = rho/s
                frequencies, weights, bias = grid(mode, n, rho, s)
                assert len(frequencies) == len(weights) == n
                assert all(a > b for a, b in zip(frequencies, frequencies[1:]))
                assert frequencies[-1] > 0
                degree = 2 if real else 1
                v = [(f/omega)**degree for f in frequencies]
                for j, w in enumerate(weights):
                    product_weight = prod(t/(t-v[j]) for i, t in enumerate(v)
                                          if i != j)/frequencies[j]
                    assert isclose(w, product_weight, rel_tol=2e-12)
                independent_bias = 8*prod(t/(s**degree-t) for t in v)
                assert isclose(bias, independent_bias, rel_tol=2e-12)
                noise_factor = (2*n-1) if real else (4*n*n-1)/3
                assert isclose(omega*fsum(map(abs, weights)), noise_factor, rel_tol=1e-13)
                for k in range(n):
                    y = [f*t**k for f, t in zip(frequencies, v)]
                    assert abs(fsum(a*b for a, b in zip(y, weights)) - (k == 0)) < 1e-12
                count += 1
    print(count, "grids checked against direct Lagrange products and monomial data")


def check_intervals():
    """Synthetic analytic functions test the interpolation, not the bulk equations."""
    H, M, rho, s, delta = 1.25, 2., 0.1, 1.8, 1.e-9
    for mode in ("real", "laplace"):
        for n in (2, 4, 8, 12):
            frequencies, w, b = grid(mode, n, rho, s)
            # Y(k) = H + 37k - H(k/rho)^2/(1+k/(2rho)) meets the remainder bound.
            exact = []
            for f in frequencies:
                k = -1j*f if mode == "real" else f
                z = k/rho
                exact.append(f*(H + 37*k - H*z*z/(1+z/2)).real)
            value = fsum(a*y for a, y in zip(w, exact))
            assert abs(value-H) <= b*H + 1e-13
            for sign in (-1, 1):
                y = [v + sign*copysign(delta, a) for v, a in zip(exact, w)]
                centre, lo, hi = interval(mode, y, rho, s, delta, M)
                assert lo <= H <= hi
                assert abs(centre-value-sign*delta*fsum(map(abs, w))) < 1e-13
    try:
        interval("laplace", [0.]*8, rho, s, 0., M)
    except ValueError:
        pass
    else:
        raise AssertionError("An exact zero estimate with b<1 excludes positive area")
    print("Contact cancellation, both worst noise signs and invalid zero data checked")


def check_stability():
    C0, g = 15., .12
    M, rho = stability_scale(C0, g)
    assert isclose(M, 5**(2/3))
    assert isclose(1/rho, 8*129.5*10**(2/3)/.12)
    for mode in ("real", "laplace"):
        freq, w, b = grid(mode, 6, rho, 2.)
        for H in (.0001, 1.02):
            delta = 1.e-12
            for sign in (-1, 1):
                data = [f*(H+(0 if mode == "real" else 200*f))
                        + sign*copysign(delta, weight) for f, weight in zip(freq, w)]
                value, lo, hi = stable_interval(mode, data, C0, g, 2., delta)
                assert lo <= H <= hi
                noise = delta*fsum(map(abs, w))
                assert isclose(abs(value-H), noise, rel_tol=1e-8)
                if mode == "laplace":
                    assert isclose(hi-value, noise+b*M/8)
                else:
                    assert isclose(hi, (value+noise)/(1-b/120))
    print("Stable scale, relative real and absolute Laplace intervals checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_disc()
    check_weights()
    check_intervals()
    check_stability()
