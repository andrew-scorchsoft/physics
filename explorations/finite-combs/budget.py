"""Nominal SI budget for P78. No external packages or measured comb data."""

from math import hypot, isclose, pi, sqrt

G = 6.67430e-11
HBAR = 6.62607015e-34 / (2 * pi)
KB = 1.380649e-23
PERIOD, RHO, STEP = 1e-5, 19300, 1e-12
V = 4 * (64 * 0.32 * 80.5 + 64 * 0.32) * PERIOD**3
M = RHO * V
K0 = 4 * pi * G * RHO * M
F0 = HBAR * K0  # two-sided force power density
A = K0 * STEP**2 / (4 * HBAR)
C = 0.262150345358  # |b| in P78
UX, UT = 0.300617513931, 0.663439649591


def rate(u, b, parasitic=0., faa=0., fbb=0., fab=0.):
    """Optimal initial negativity rate (/s), with signed N/m and two-sided N²/Hz."""
    if min(faa, fbb) < 0 or fab**2 > faa * fbb:
        raise ValueError("Added real spectrum must be positive semidefinite")
    ja, jb = u + faa / F0, u + fbb / F0
    jab, interaction = b + fab / F0, -b + parasitic / K0
    return A * max(0., hypot((ja - jb) / 2, jab, interaction) - (ja + jb) / 2)


def main():
    print("V (m³), m (kg), K0 and |Kg| (N/m)", V, M, K0, K0 * C)
    print("F0 (N²/Hz), A and noiseless rate (/s)", F0, A, A * C)
    for name, u, b in (("x", UX, C), ("theta", UT, -C)):
        boundary = K0 * sqrt(u**2 - b**2)
        print(name, "rate (/s), |Ktotal| boundary and slack (N/m)",
              rate(u, b), boundary, abs(boundary - K0 * C))
    assert isclose(rate(UX, C), A * (sqrt(2) * C - UX))
    assert rate(UT, -C) == 0
    independent = F0 * (sqrt(2) * C - UX)
    gamma_t = independent / (2 * M * KB)
    print("gamma*T (K/s), Q at 26.7 Hz and 10 mK", gamma_t, 2 * pi * 26.7 * .01 / gamma_t)
    print("Fuchs amplitude ratios if one- or two-sided",
          .5e-15 / sqrt(2 * independent), .5e-15 / sqrt(independent))
    for fraction in (0., .1):
        delta = fraction * K0 * C
        print("parasitic limit (N/m), equal gradients for 1 N/m shield", delta, sqrt(delta))
        assert rate(UT, -C, delta) == 0  # worst constructive sign, no extra noise
        for corr in (0, -1, 1):
            n = (hypot(C * (1 - fraction), C) - UX if corr == 0 else
                 ((C * (1 - fraction))**2 + C**2 - UX**2) / (2 * (UX - corr * C)))
            f = F0 * n
            print("corr, two-sided power, two- and one-sided amplitudes",
                  corr, f, sqrt(f), sqrt(2 * f))
            # Test both sides of each boundary in the original rate expression.
            for scale in (.999, 1.001):
                power = f * scale
                assert (rate(UX, C, delta, power, power, corr * power) > 0) == (scale < 1)


if __name__ == "__main__":
    main()
