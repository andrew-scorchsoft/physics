"""Independent P77 replication. Run with Python 3, NumPy and mpmath."""
from math import pi, sqrt
import mpmath as mp
import numpy as np

THICKNESS = 20
N = 2**25
CASES = [
    ((32, 45), (0.36, 0.40), (True, False)),
    ((42, 50), (0.44, 0.47), (True, True)),
]


def direct(widths):
    """Compute both axes independently, including the y-constant mode."""
    w = np.array(widths) / 100
    x = np.sqrt(np.outer(w, w))
    y = np.zeros((2, 2))
    # For these rational widths the sine numerators repeat every 200 modes.
    k = np.arange(200)
    coeff = np.sin(pi * k[:, None] * w) / np.sqrt(w)
    coeff[:, 1] *= (-1)**k
    block = 2**17
    for first in range(1, N + 1, block):
        n = np.arange(first, first + block)
        c = coeff[n % 200] / (pi * n[:, None])
        t = 2 * pi * THICKNESS * n
        response = -np.expm1(-t) / t
        x += 2 * (c.T @ (response[:, None] * c))
        y += 2 * (c.T @ ((1 - response)[:, None] * c))
    return x, y


def resummed(widths):
    """Sum the sine products as differences of cosines at high precision."""
    with mp.workdps(45):
        w = [mp.mpf(i) / 100 for i in widths]
        h = 2 * mp.pi * THICKNESS

        def sums(phase):
            z = mp.expjpi(phase)
            all_modes = mp.re(mp.polylog(2, z))
            normal = mp.re(mp.polylog(3, z) - mp.polylog(3, z * mp.exp(-h))) / h
            return normal, all_modes - normal

        result = np.zeros((2, 2, 2))
        for i, a in enumerate(w):
            for j, b in enumerate(w):
                left = sums(i - j + a - b)
                right = sums(i - j + a + b)
                for axis in range(2):
                    g = (left[axis] - right[axis]) / (mp.pi**2 * mp.sqrt(a * b))
                    result[axis, i, j] = float(g + (mp.sqrt(a*b) if axis == 0 else 0))
        return result


def rates(gram, widths):
    """Layton & Panella (2612.39828v1), Eqs. (8), (9) and (18)."""
    w = np.array(widths) / 100
    s = -gram * np.sqrt(np.outer(w, w))
    j = -2 * s
    a, b, c = j[0, 0], j[1, 1], j[0, 1]
    raw = (sqrt((a-b)**2 + 4*c*c + 16*s[0, 1]**2) - a - b) / 2
    margin = 4*s[0, 1]**2 - np.linalg.det(j)
    return max(0., raw), margin, generator_rate(s, j)


def generator_rate(s, j):
    """Direct Eq. (3) derivative projected onto the partial transpose's kernel."""
    z = np.diag([1., -1.])
    ops = [np.kron(z, np.eye(2)), np.kron(np.eye(2), z)]
    rho = np.ones((4, 4)) / 4
    dr = np.zeros_like(rho, dtype=complex)
    for i, p in enumerate(ops):
        for k, q in enumerate(ops):
            h = p @ q
            dr -= 1j * s[i, k] * (h @ rho - rho @ h)
            comm = p @ rho - rho @ p
            dr -= j[i, k] * (q @ comm - comm @ q) / 2
    pt = dr.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    had = np.array([[1., 1.], [1., -1.]])
    kernel = np.kron(had, had)[:, 1:] / 2
    eig = np.linalg.eigvalsh(kernel.T @ pt @ kernel)
    return abs(np.minimum(0., eig).sum())


def test_cells():
    failures = []
    for widths, (lo, hi), positive in CASES:
        truncated = direct(widths)
        full = resummed(widths)
        print(widths, "axis   u                v                b"
              "                rate             Eq.9 margin")
        for i, axis in enumerate("xy"):
            label = f"{widths} {axis}"
            g = full[i]
            u, v, b = g[0, 0], g[1, 1], g[0, 1]
            r, m, alt = rates(g, widths)
            short = rates(truncated[i], widths)[0]
            dg = np.max(np.abs(g - truncated[i]))
            print(f"{axis:>12} {u:.13f}  {v:.13f}  {b:+.13f}  {r:.13f}  {m:+.13f}")
            print(f"  max |ΔG| {dg:.3g}  |Δrate| {abs(short-r):.3g}"
                  f"  |Eq.3 - Eq.8| {abs(alt-r):.3g}")
            for name, ok in [
                ("sign", (-1)**i * b > 0),
                ("window", lo < abs(b) < hi),
                ("rate", r > .001 if positive[i] else r < 1e-7),
                ("criterion", (m > 0) == positive[i]),
                ("generator", abs(alt-r) < 1e-12),
                ("convergence", max(dg, abs(short-r)) < 1e-7),
            ]:
                if not ok:
                    failures.append(f"{label} {name}")
        residual = abs(truncated[0][0, 1] + truncated[1][0, 1])
        print(f"  direct |bx+by| {residual:.3g}")
        if max(residual, abs(full[:, 0, 1].sum())) >= 1e-7:
            failures.append(f"{widths} opposite cross elements")
    if failures:
        raise AssertionError(failures)
    print("P77 PASS")


if __name__ == "__main__":
    test_cells()
