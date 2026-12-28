"""D150. Two exact traces for the 14-pair example and a separate parity control."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


N = 14


def rotation_trace():
    """F05 four-factor trace. Expand f(m) on the integer lattice, period six."""
    # f(m) = (4 cos(pi m / 3) - (-1)**m) / 3
    coeff = {-1: F(2, 3), 1: F(2, 3), 3: F(-1, 3)}
    sine = {-1: F(-1, 2), 1: F(1, 2), 3: F(1)}

    def cosine_even(k):
        # cos(k*pi/6) for even k
        return F((2, 1, -1, -2, -1, 1)[(k // 2) % 6], 2)

    total = 0
    for k, l, h, q in product(coeff, repeat=4):
        cos_product = F(3, 4) if k != 3 and h != 3 else 0
        base = cos_product * cosine_even(l + q) - sine[k] * sine[h] * cosine_even(l - q)
        total += coeff[k] * coeff[l] * coeff[h] * coeff[q] * base**N
    return total


def walsh_trace():
    """Compute tr(ABAB)/2**N directly in the X basis using Hamming distances."""
    def sign(weight):
        return 1 if (weight - N // 2) % 6 in (0, 1, 5) else -1

    total = 0
    for d in range(N + 1):
        # Fix the d flipped positions. Count strings by ones inside and outside.
        entry = correlation = 0
        for j in range(d + 1):
            for k in range(N - d + 1):
                term = comb(d, j) * comb(N - d, k) * sign(j + k)
                entry += term * (-1)**j  # 2**N times the entry of B
                correlation += term * sign(d - j + k)
        total += comb(N, d) * correlation * entry**2
    return F(total, 2**(3 * N))


def exp_minus_upper(x):
    """Upper bound exp(-x) by keeping the first 49 terms of exp(x)."""
    assert x > 0
    return 1 / sum(x**j / factorial(j) for j in range(49))


def main():
    u = rotation_trace()
    assert u == walsh_trace()
    sharp = (9 - u) / 4
    assert sharp == F(148883871047, 68719476736)
    cosine = F(99, 100)
    parity = 3 * cosine**N - (4 * cosine**3 - 3 * cosine)**N

    noise = F(9, 100)
    # Each of four correlations changes by at most twice the tail probability.
    loss = 16 * exp_minus_upper(1 / (8 * noise**2))
    assert sharp - loss > F("2.16654")
    assert parity - loss > F("2.33423")

    trials, threshold = 24000, 18240
    cut = F(threshold, trials)
    win = F(1, 2) + (sharp - loss) / 8
    margin = min(cut - F(3, 4), win - cut)
    assert margin == F("0.01")
    assert exp_minus_upper(2 * trials * margin**2) < F("0.01")
    print("Sharp CHSH from both traces", sharp)
    print("Lower bounds after rounding and saturation")
    print("Cubic > 2.16654, separate parity > 2.33423")
    print("Each test error < 1% with", trials, "trials and", threshold, "wins required")


if __name__ == "__main__":
    main()
