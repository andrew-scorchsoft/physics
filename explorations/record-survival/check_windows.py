"""D175. Numerical checks for REVIEW.md, BLIND.md (4), (5), (9) and F08-REVIEW.md."""
from math import ceil, comb, exp, expm1, floor, log, log1p, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import binom

from verify_optima import endpoint, witness


def log_difference(a, b):
    """Log of exp(a) - exp(b), including negligible subtractions."""
    assert a > b
    return a + log(-expm1(b - a))


def windows():
    n, t = 10**8, .75
    w = log(n)
    slope = log(t / (1 - t))
    t2 = t**2 / (t**2 + (1 - t)**2)
    log_c = n * log(2 * (t**2 + (1 - t)**2))

    def count(level):
        # Invert log r(k) without ever forming r, e_n or Gamma**n.
        return (level - n * log(2 * (1 - t))) / slope

    def minus_log_error(p, offset):
        j = p * log(2*p) + (1 - p) * log(2*(1 - p))
        return n*j + offset * sqrt(n*p*(1 - p)) * slope

    print(" b       gap bounds and limit          normalised bounds and limit")
    for b in (-1, 0, 1):
        a = minus_log_error(t, b)
        # The lower bound uses L >= a+w, the upper bound uses L > a-w.
        tail = binom.logsf(ceil(count(a + w)) - 1, n, t)
        low = exp(log_difference(tail, -a - w))
        tail = binom.logsf(floor(count(a - w)), n, t)
        high = exp(np.logaddexp(tail, -w/2))

        log_t = (log_c + minus_log_error(t2, 2*b)) / 2
        log_qm = binom.logcdf(floor(count(log_t - w)), n, t2)
        log_qp = binom.logcdf(floor(count(log_t + w)), n, t2)
        # Finite lower bound from sin(2z)/2 >= z(1 - 2*z_max**2/3).
        z_max = exp(-w - log_qm/2)
        assert z_max <= pi/4
        gain = log_qm/2 + log1p(-2*z_max**2/3)
        lower = exp(log_difference(gain, -log_c/2))
        upper = exp(np.logaddexp(log_qp/2, -w))

        assert low < ndtr(-b) < high
        assert lower < sqrt(ndtr(b)) < upper
        if b == 0:
            # REVIEW.md rounds the bounds outwards to five places.
            assert floor(low*1e5) == 49848 and ceil(high*1e5) == 50163
            assert floor(lower*1e5) == 70554 and ceil(upper*1e5) == 70865
        print(f"{b:2}  {low:.8f} {ndtr(-b):.8f} {high:.8f}   "
              f"{lower:.8f} {sqrt(ndtr(b)):.8f} {upper:.8f}")


def common_phase():
    for n in range(1, 9):
        d = 2**n
        rho = np.zeros((d, d), complex)
        # The density matrix has harmonics -n through n. These roots of
        # unity integrate every entry exactly in exact arithmetic.
        for phi in 2*pi*np.arange(n+1)/(n+1):
            qubit = np.array([1, np.exp(1j*phi)]) / sqrt(2)
            state = np.array([1])
            for _ in range(n):
                state = np.kron(state, qubit)
            rho += np.outer(state, state.conj()) / (n+1)
        weights = [x.bit_count() for x in range(d)]
        np.testing.assert_allclose(rho, np.equal.outer(weights, weights)/d,
                                   atol=1e-14, rtol=0)
        helstrom = np.abs(np.linalg.eigvalsh(rho - np.eye(d)/d)).sum()/2
        sizes = [comb(n, k) for k in range(n+1)]
        blocks = sum(m * endpoint(m, 1) for m in sizes)/d
        np.testing.assert_allclose([blocks, helstrom], 1 - (n+1)/d,
                                   atol=1e-13, rtol=0)
        print(f"common phase, n={n}, unrestricted gap {helstrom:.9f}")


def ten_records():
    d = 2**10
    e = 2*(d - 1)/d**2
    # Apply the two projectors to one basis input. All others are permutations.
    accept = np.full(d, 1/d)
    reject = -accept
    reject[0] += 1
    correct = accept[0]**2 + reject[0]**2
    conditional = accept[0]**2 / (accept @ accept)
    gap = 1 - accept @ accept
    # Independent check of the sealed root using the whole posterior.
    q = np.full(d, e/(d - 1))
    q[0] = 1 - e
    sealed = brentq(lambda x: np.sum(q/(q+x)) - 1, 0, 1, xtol=1e-15)
    np.testing.assert_allclose([correct, conditional, gap, sealed],
                               [1-e, 1/d, endpoint(d, e), witness(d, e)],
                               atol=1e-13, rtol=0)
    decision, outside = (1 + gap)/2, (1 + sealed)/2
    np.testing.assert_allclose([correct, decision, sealed, outside],
                               [.9980487823, .99951171875, .04511489, .5225574451],
                               atol=5e-9, rtol=0)
    print(f"ten records, whole word {correct:.11f}, conditional {conditional:.11f}, "
          f"decision {decision:.11f}, sealed gap {sealed:.11f}, "
          f"sealed decision {outside:.11f}")


if __name__ == "__main__":
    windows()
    common_phase()
    ten_records()
