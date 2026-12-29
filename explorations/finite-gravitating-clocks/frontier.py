"""Prescribed relational clock frontier, using the spectral dual in FRONTIER.md.

Run python frontier.py N h Omega epsilon [--errors 0.1 0.1].
Phases in radians. Floating-point illustration, not a certified bound.
"""
import argparse
import numpy as np
from scipy.linalg import eigh_tridiagonal


def solve(n, h, omega, epsilon):
    if n < 1 or not np.all(np.isfinite([h, omega, epsilon])):
        raise ValueError("Need N >= 1 and finite parameters")
    if h < 0 or omega < 0 or (n-1)*h > np.pi or n*omega > 2*np.pi:
        raise ValueError("Require h, Omega >= 0, (N-1)h <= pi and N Omega <= 2 pi")
    j = np.arange(n+1, dtype=float)
    d = np.sin((j-n/2)*omega/2)**2
    edge = np.cos((j[:-1]-(n-1)/2)*h/2)
    if epsilon < d.min():
        raise ValueError(f"Below the disturbance floor {d.min()}")
    if epsilon == d.min() and omega > 0:
        x = (d == d.min()).astype(float)
        x /= np.linalg.norm(x)
    else:
        def top(lam):
            # Subtract the cost floor to keep the central block well scaled.
            _, vec = eigh_tridiagonal(-lam*(d-d.min()), edge/2,
                                      select='i', select_range=(n, n))
            x = np.abs(vec[:, 0])
            x = x + x[::-1]
            return x / np.linalg.norm(x)

        x = top(0.)
        if d @ (x*x) > epsilon:
            lo, hi = 0., 1.
            for _ in range(160):
                x = top(hi)
                if d @ (x*x) <= epsilon:
                    break
                lo, hi = hi, 2*hi
            else:
                raise ArithmeticError("Could not resolve budget near the floor")
            for _ in range(70):
                mid = (lo+hi)/2
                candidate = top(mid)
                if d @ (candidate*candidate) <= epsilon:
                    x, hi = candidate, mid
                else:
                    lo = mid
    return edge @ (x[1:]*x[:-1]), d @ (x*x), x*np.exp(1j*h*j*(j-1)/4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int)
    for name in ("h", "Omega", "epsilon"):
        parser.add_argument(name, type=float)
    parser.add_argument("--errors", type=float, nargs="*", default=[])
    args = parser.parse_args()
    p = np.array(args.errors)
    if not np.all((p >= 0) & (p <= .5)):
        parser.error("Each independent pure mark needs error in [0, 0.5]")
    score, cost, amplitudes = solve(args.N, args.h, args.Omega, args.epsilon)
    retained = np.prod(2*np.sqrt(p*(1-p)))
    print(f"Unmarked bias {score:.12g}, network error {cost:.12g}")
    print(f"Sign success with sealed marks {(1+retained*score)/2:.12g}")
    print("Reference amplitudes", amplitudes)
