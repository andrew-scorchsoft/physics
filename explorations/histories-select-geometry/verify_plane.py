"""P37. Test the frozen pentagon in PLANE-FREEZE.md. Python 3 and mpmath."""
from collections import Counter
from itertools import combinations
from mpmath import mp

mp.dps = 80
I = range(5)
ANGLES = [mp.pi / 20 + 2 * mp.pi * i / 5 for i in I]
X, H = list(map(mp.cos, ANGLES)), list(map(mp.sin, ANGLES))
ORIGIN = [(0, x, 0, h) for x, h in zip(X, H)]
SHIFT = []
for x, h in zip(X, H):
    radial = h**4 / 12 + h**2 / 6
    SHIFT.append((h**3 / 6, radial * x, -2 * x * h / 3, radial * h))
MASKS = [n for n in range(32) if 2 <= n.bit_count() <= 4]
assert len(MASKS) == 25


def translate(point, delta, a):
    return tuple(p + a * d for p, d in zip(point, delta))


def witness(mask, side):
    """Unperturbed witness, its one shift, and the requested signs."""
    f = [-1 if mask & (1 << i) else 1 for i in I]
    z = 2 * mp.fdot(f, [mp.expj(2 * theta) for theta in ANGLES]) / 5
    s = mp.cot(mp.arg(z) / 2)
    t = side * mp.sqrt(1 + s**2)
    m = t**2 / (6 * abs(z))
    assert abs(6 * m * z - (s + 1j)**2) < mp.mpf('1e-70')

    residual = []
    for i, (tau, dx, eta, dz) in enumerate(SHIFT):
        x, h = X[i], H[i]
        fixed = (t + h)**2 * (x**2 - s**2) / 6
        residual.append(fixed + 2 * (t*tau + x*dx + h*dz - s*eta) - m*f[i])
    dt = sum(residual) / (10 * t)
    bx, bz = mp.fdot(X, residual) / 5, mp.fdot(H, residual) / 5
    # The frozen claim fails. Preserve the specified three Fourier
    # coefficients and measure the uncorrectable second harmonic.
    err = [residual[i] - 2*(t*dt + X[i]*bx + H[i]*bz) for i in I]
    for i in I:
        assert abs(err[i] - s*mp.sin(2*ANGLES[i])/3) < mp.mpf('1e-70')
    return (t, 0, s, 0), (dt, bx, 0, bz), f, err


def q(a, b):
    return sum((p-r)**2 for p, r in zip(a[1:], b[1:])) - (a[0]-b[0])**2


def u(a):
    return (a[0]-a[3])/mp.sqrt(2)


def v(a):
    return (a[0]+a[3])/mp.sqrt(2)


def check_modes(mask, side, p, d, errors):
    """Rebuild the shift from derivatives of straight actions by QR."""
    omitted = [i for i in I if mask & (1 << i) == 0]
    z = 4 * sum((X[i] + mp.j*H[i])**2 for i in omitted) / 5
    s = (abs(z) + z.real)/z.imag
    t = side*mp.hypot(1, s)
    assert max(abs(t-p[0]), abs(s-p[2])) < mp.mpf('1e-70')

    def line(a, i, shift):
        A, B = translate(ORIGIN[i], SHIFT[i], a), translate(p, shift, a)
        def profile(r):
            return sum(j*((1-r)*A[k]+r*B[k])**2 for k, j in ((1, 1), (2, -1)))
        simpson = (profile(0) + 4*profile(mp.mpf('0.5')) + profile(1))/6
        return q(A, B) + a*(u(A)-u(B))**2*simpson

    basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 1)]
    design, rhs = [], []
    for i in I:
        def derivative(shift):
            return mp.diff(lambda a: line(a, i, shift), 0)
        fixed = derivative((0, 0, 0, 0))
        target = (1 if i in omitted else -1)*(1+s*s)/(6*abs(z))
        design.append([derivative(e) - fixed for e in basis])
        rhs.append(target - fixed)
        assert abs(derivative(d) - target - errors[i]) < mp.mpf('1e-68')
    fitted, _ = mp.qr_solve(mp.matrix(design), mp.matrix(rhs))
    assert mp.norm(fitted - mp.matrix([d[0], d[1], d[3]])) < mp.mpf('1e-68')


def action(x, y, k):
    """On-shell endpoint formula for the x and y axes respectively."""
    def term(p, r, c, s):
        return k*((p*p + r*r)*c(k) - 2*p*r) / s(k)
    return term(*x, mp.cosh, mp.sinh) + term(*y, mp.cos, mp.sin)


def shoot(ends, forcing):
    """Taylor shooting for X''=forcing(r)X. Two real basis solutions in one complex series."""
    c = [mp.mpc(1), mp.j]
    for n in range(len(forcing)):
        rhs = mp.fdot(forcing[:n+1], c[n::-1])
        c.append(rhs / ((n+1)*(n+2)))
    F = mp.fsum(c)
    G = mp.fdot(range(len(c)), c)
    start, end = ends
    slope = (end - F.real*start)/F.imag
    return end*(G.real*start + G.imag*slope) - start*slope


def check_pair(a, left, right, sign, label, anchor, scores):
    def record(name, value):
        scores.setdefault(name, []).append((value, label))
    if u(right) < u(left):
        left, right = right, left
    T = u(right) - u(left)
    b = a*T*T
    assert 0 < b < mp.mpf('0.5'), label
    x, y = (left[1], right[1]), (left[2], right[2])
    M2 = max(p*p + r*r for p, r in zip(x, y))

    # Use the same endpoints in all three metrics. Cartesian and null
    # coordinate versions of the flat term must agree.
    flat = q(left, right)
    longitudinal = 2*T*(v(right)-v(left))
    assert abs(flat - ((x[0]-x[1])**2 + (y[0]-y[1])**2 - longitudinal)) < mp.mpf('1e-70')

    def moment(p, r):
        return (p*p + p*r + r*r)/3
    straight = flat + b*(moment(*x) - moment(*y))
    error = 2*b*b*M2
    # 1 - cos(z) <= z^2/2 everywhere, including intervals that cross u=0.
    drift = b*M2*max(abs(u(left)), abs(u(right)))**2 / 500000
    factor = sign if anchor else sign/a
    lower = factor*straight - (error*abs(factor) if sign > 0 else 0)
    cosine_lower = lower - abs(factor)*drift
    upper = factor*straight + (error*abs(factor) if sign < 0 else 0)
    cosine_upper = upper + abs(factor)*drift
    assert lower > 0, ('wrong or ambiguous constant bound', label)
    assert cosine_lower > 0, ('wrong or ambiguous cosine bound', label)

    constant = action(x, y, mp.sqrt(b)) - longitudinal
    assert straight-error <= constant <= straight, label
    if anchor:
        assert flat > 0 and constant > 0, label
    else:
        assert factor*constant > mp.mpf('0.08'), label
    assert lower <= factor*constant <= upper, label

    # Independent action evaluation by solving the transverse initial
    # value problems. No use of the closed form in these propagations.
    def propagated(profile):
        return shoot(x, profile) + shoot(y, [-p for p in profile]) - longitudinal
    diff = abs(propagated([b]+[0]*14) - constant)
    record('constant disagreement', diff)
    assert diff < mp.mpf('1e-55'), (label, diff)

    # Recurrence for b*cos((u0+r*T)/500). Integrate the product with
    # each squared linear path directly as a second check on drift.
    z, w = u(left)/500, T/500
    coeff = [b*mp.cos(z), -b*w*mp.sin(z)]
    for n in range(2, 35):
        coeff.append(-w*w*coeff[n-2] / (n*(n-1)))

    def integral(p, r):
        d = r-p
        return sum(c*(p*p/(n+1) + 2*p*d/(n+2) + d*d/(n+3))
                   for n, c in enumerate(coeff))
    line = flat + integral(*x) - integral(*y)
    oscillating = propagated(coeff)
    assert abs(straight-line) <= drift and line-error <= oscillating <= line, label
    assert cosine_lower <= factor*oscillating <= cosine_upper, label

    prefix = 'anchor ' if anchor else 'cross '
    for name, value in [('constant', factor*constant), ('constant bound', lower),
                        ('cosine', factor*oscillating), ('cosine bound', cosine_lower),
                        ('flat', factor*flat)]:
        record(prefix + name, value)


def run(a):
    scores = {}
    A = [translate(p, d, a) for p, d in zip(ORIGIN, SHIFT)]
    for i, j in combinations(I, 2):
        check_pair(a, A[i], A[j], 1, (i, j), True, scores)
    points = A.copy()
    for mask in MASKS:
        for side in (-1, 1):
            p, d, f, errors = witness(mask, side)
            check_modes(mask, side, p, d, errors)
            B = translate(p, d, a)
            points.append(B)
            for i in I:
                label = (mask, side, i)
                scores.setdefault('derivative discrepancy', []).append((abs(errors[i]), label))
                dt = side*(u(B) - u(A[i]))
                assert dt > 0 and side*(B[0]-A[i][0]) > 0, label
                scores.setdefault('oriented u gap', []).append((dt, label))
                check_pair(a, A[i], B, f[i], label, False, scores)
    assert len(set(points)) == 55
    assert max(abs(u(p)) for p in points) < 5 and a*10**2 < mp.mpf('0.5')
    assert len(scores['cross constant']) == 250 and len(scores['anchor constant']) == 10
    failed = [label for margin, label in scores['cross flat'] if margin <= 0]
    assert failed and all(abs(val) > mp.mpf('1e-40') for val, _ in scores['cross flat'])
    print('a =', a)
    for name, rows in scores.items():
        val, label = (max if name.endswith(('disagreement', 'discrepancy')) else min)(rows)
        print(f'{name:23s}', mp.nstr(val, 18), label)
    unequal = sum(err > mp.mpf('1e-65') for err, _ in scores['derivative discrepancy'])
    assert unequal == 250  # regression check on the failed claim
    print('Frozen derivative identity failed', unequal, 'of 250')
    print('Wave signs and margins passed for 250 cross-pairs and 10 anchor pairs')
    print('Flat failed', len(failed), 'of 250', Counter(side for _, side, _ in failed))
    for side in (-1, 1):
        print('side', side, 'failed mask -> anchors',
              {m: [i for i in I if (m, side, i) in failed] for m in MASKS
               if any((m, side, i) in failed for i in I)})
    return failed


def replay():
    # A separate integer-coordinate flat lab. The policy discards
    # exactly those available routes leading to the positive labels.
    anchors = [(0, i, 0, 0) for i in I]
    assert all(q(p, r) > 0 for p, r in combinations(anchors, 2))
    answers, hidden = [], []
    for side in (-1, 1):
        for mask in MASKS:
            B = (40*side, 0, mask, 0)
            row = 0
            for i, A in enumerate(anchors):
                available = q(A, B) < 0 and side*(B[0]-A[0]) > 0
                assert available
                retain = bool(mask & (1 << i))
                if available and retain:
                    row |= 1 << i
                elif available:
                    hidden.append((mask, side, i))
            assert row == mask
            answers.append(row.bit_count())
    assert Counter(answers) == {2: 20, 3: 20, 4: 10}
    assert sum(answers) == 140 and len(hidden) == 110
    print('Flat replay', len(answers), 'rows,', sum(answers), 'retained,',
          len(hidden), 'false spacelike labels')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    flat1, flat2 = (run(mp.mpf(scale)) for scale in ('1e-8', '1e-9'))
    assert flat1 == flat2 and len(flat1) == 56
    replay()
    print('Geometric and replay tests passed. Frozen derivative identity FALSE.')
