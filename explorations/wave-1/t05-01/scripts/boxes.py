"""Energies between rectangular blocks, as elementary functions, usable with interval arithmetic.

U(A,B) = (1/(V_A V_B)) * double integral of 1/|x-y| over two axis-parallel blocks.
It is a signed sum of 64 values of a function f with d^6 f/(dx^2 dy^2 dz^2) = 1/r.
Pass a context `c` (mpmath.mp or mpmath.iv); inputs must be Fractions, so nothing is rounded silently.
"""
from fractions import Fraction as Q


def num(c, q):
    return c.mpf(q.numerator) / q.denominator


def atan(c, x):
    """arctan for real x. mpmath.iv has no atan, so there we bracket it with an alternating series."""
    if c.__class__.__name__ != "MPIntervalContext":
        return c.atan(x)
    if not (x >= 0):
        raise ValueError("f is only called with non-negative arguments")
    # two halvings: atan x = 4 atan(y), y < tan(pi/8) = 0.4143
    for _ in range(2):
        x = x / (1 + c.sqrt(1 + x * x))
    s, p, n = c.mpf(0), x, 0
    while n < 80:
        s = s + p / (2 * n + 1) if n % 2 == 0 else s - p / (2 * n + 1)
        p, n = p * x * x, n + 1
    last = (p / (2 * n + 1)).b          # alternating series: error is at most the next term
    return 4 * (s + c.mpf([-last, last]))


def f(c, X, Y, Z):
    X, Y, Z = abs(X), abs(Y), abs(Z)    # f is even in each argument
    x, y, z = (num(c, q) for q in (X, Y, Z))
    r = c.sqrt(num(c, X * X + Y * Y + Z * Z))
    out = r * num(c, X**4 + Y**4 + Z**4 - 3 * (X*X*Y*Y + Y*Y*Z*Z + Z*Z*X*X)) / 60
    for (P, p, A, B) in ((X, x, Y, Z), (Y, y, Z, X), (Z, z, X, Y)):
        if P and (A or B):
            coef = num(c, 6 * A * A * B * B - A**4 - B**4) / 24
            out += coef * p * c.log((p + r) / c.sqrt(num(c, A * A + B * B)))
    if X and Y and Z:
        for (p, q, s) in ((x, y, z), (y, z, x), (z, x, y)):
            out -= p * q * s**3 / 6 * atan(c, p * q / (s * r))
    return out


def energy(c, A, B, shift=(0, 0, 0)):
    """A, B = (size (3), centre (3)); returns the mean of 1/r between them, B moved by `shift`."""
    pts = []
    for i in range(3):
        a, b, s = A[0][i], B[0][i], B[1][i] + shift[i] - A[1][i]
        pts.append(((s + (a+b)/2, 1), (s - (a+b)/2, 1), (s + (a-b)/2, -1), (s - (a-b)/2, -1)))
    tot = {}
    for u, i in pts[0]:
        for v, j in pts[1]:
            for w, k in pts[2]:
                key = (abs(u), abs(v), abs(w))
                tot[key] = tot.get(key, 0) + i * j * k
    vol = Q(1)
    for i in range(3):
        vol *= A[0][i] * B[0][i]
    s = c.mpf(0)
    for key, n in tot.items():
        if n:
            s += n * f(c, *key)
    return s / num(c, vol)


def pair(c, w1, w2):
    """<w1, w2> for signed lists of (mass, block)."""
    s = c.mpf(0)
    for m, A in w1:
        for n, B in w2:
            s += num(c, m * n) * energy(c, A, B)
    return s


def sideways_plates(c, side=Q(2), t=Q(1, 10), gap=Q(1, 10), a=Q(1)):
    """Two equal square plates facing each other, both shifted by a along an edge. Returns E, X, G."""
    A = ((side, side, t), (Q(0),) * 3)
    d = t + gap
    E = 2 * (energy(c, A, A) - energy(c, A, A, (a, Q(0), Q(0))))
    X = 2 * (energy(c, A, A, (Q(0), Q(0), d)) - energy(c, A, A, (a, Q(0), d)))
    return E, X, E / X


def spire_layers(sides, step, a):
    """Stack of square blocks, widest at z=0, narrowing towards z<0, moved along z by a.
    Returns (density before) - (density after): only thin slabs of thickness a at each ledge survive."""
    out, z = [], Q(0)
    prev = Q(0)
    for i, s in enumerate(list(sides) + [Q(0)]):
        # surface at depth z between block side `prev` (above) and s (below)
        if s:
            out.append((s * s * a, ((s, s, a), (Q(0), Q(0), z))))
        if prev:
            out.append((-prev * prev * a, ((prev, prev, a), (Q(0), Q(0), z))))
        prev = s
        z -= step
    return out


def facing_spires(c, sides, step, a, gap):
    """A spire and the same spire turned upside down, wide faces together, both shifted along the axis."""
    w = spire_layers(sides, step, a)
    D = a + gap                          # distance between the mean positions of the two wide faces
    m = [(q, (sz, (ce[0], ce[1], D - ce[2]))) for q, (sz, ce) in w]
    E, X = pair(c, w, w), pair(c, w, m)
    return E, abs(X), E / abs(X)
