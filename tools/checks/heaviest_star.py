"""Claims C01 and R24: is the heaviest star always the most compact?

A two-layer star in units where G = c = 1 and the transition pressure sets the scale.
Below p = 1/5 the density is 1 + p, above it 5 + p. Sound travels at light speed in both layers.
This example isn't ours: it was posted publicly on 20 December 2026 (see C01). The code is a separate check.

Stars whose mass rises with central pressure are counted as stable, which is the usual test within a family.
Needs NumPy and SciPy. Runs in a few seconds.
"""
import numpy as np
from scipy.integrate import solve_ivp

PT = 0.2
eps = lambda p: (1.0 if p <= PT else 5.0) + p

def star(pc):
    """Integrate outwards from the centre, stopping at the jump and then at the surface."""
    def rhs(r, y, inner):
        p, m = y
        e = (5.0 if inner else 1.0) + p
        return [-(e + p) * (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m)), 4 * np.pi * r**2 * e]
    r0 = 1e-6; y = [pc, 4 / 3 * np.pi * r0**3 * eps(pc)]; r = r0
    for inner, stop in ((True, PT), (False, 0.0)) if pc > PT else ((False, 0.0),):
        hit = lambda r, y, inner, stop=stop: y[0] - stop
        hit.terminal, hit.direction = True, -1
        s = solve_ivp(rhs, (r, 5), y, args=(inner,), events=hit, rtol=1e-10, atol=1e-13, method="DOP853")
        r, y = s.t[-1], [stop, s.y[1, -1]]
    return y[1], r

if __name__ == "__main__":
    pc = np.unique(np.concatenate([np.geomspace(0.01, PT, 80), np.geomspace(PT * 1.0001, 30, 400)]))
    M, R = np.array([star(p) for p in pc]).T; C = M / R
    first = pc <= PT
    i = np.flatnonzero(first)[np.argmax(M[first])]
    second = np.flatnonzero(~first)
    low = second[np.argmin(M[second][: np.argmax(pc[second] > 2)])]            # mass minimum after the jump
    top = low + np.argmax(M[low:])                                             # next mass maximum
    print(f"first family, heaviest:  M = {M[i]:.4f}  R = {R[i]:.4f}  M/R = {C[i]:.4f}")
    print(f"second family starts at: M = {M[low]:.4f}  central pressure {pc[low]:.3f}")
    print(f"second family, heaviest: M = {M[top]:.4f}  R = {R[top]:.4f}  M/R = {C[top]:.4f}  central pressure {pc[top]:.3f}")
    assert M[top] < M[i] and C[top] > C[i] and M[low] < M[top]
    print("The lighter star is the more compact one.")
