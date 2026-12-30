"""Independent cubic zero-energy integral for D274. OpenAI Codex."""
from math import pi, sin, sqrt

from scipy.integrate import dblquad


def angular():
    """Return the Brillouin-zone mean of 1/T and a quadrature error estimate."""
    # Integrating over z gives 1/sqrt(a(a+4)). Fold to 0 < y < x < pi
    # and set y = tx. The Jacobian x removes the remaining corner singularity.
    def integrand(t, x):
        if x == 0:
            return 1 / (pi**2 * sqrt(1 + t*t))
        a = 4 * (sin(x / 2)**2 + sin(t * x / 2)**2)
        return 2 * x / (pi**2 * sqrt(a * (a + 4)))

    return dblquad(integrand, 0, pi, 0, 1, epsabs=1e-13, epsrel=1e-13)


if __name__ == "__main__":
    value, error = angular()
    print(f"I(0) = {value:.15g}, estimated error {error:.2g}")
