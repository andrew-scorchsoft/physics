"""OpenAI Codex, independent P42 test of FREEZE.md (2b07fff5).

Only Python 3.12 and mpmath 1.3.0. Analytic propagation at finite
high precision, without fitted parameters, random samples or omitted rows.
"""
from fractions import Fraction
from itertools import combinations

from mpmath import mp

MASKS = [m for m in range(64) if 2 <= m.bit_count() <= 5]
PAIRS = range(3)
BITS = range(6)
FAILURES = []


def check(condition, *label):
    if not condition:
        FAILURES.append(label)


def signs(mask):
    return [-1 if mask >> i & 1 else 1 for i in BITS]


def sources(a):
    anchors = []
    axes = []
    for k in PAIRS:
        theta = mp.pi/12 + 2*mp.pi*k/3
        c, s = mp.cos(theta), mp.sin(theta)
        axes.append((c, s))
        D, E = c*c - s*s, 2*c*s
        for orientation in (+1, -1):
            tilt = mp.mpf(orientation)/50
            p = (-24*D + 8*E - 3*tilt)/3
            q = (-9*D + E)/6
            r = (26*D - 6*E + tilt)/6
            scale = orientation * (1 + a*r)
            anchors.append((a*p, a*q, scale*c, scale*s))
    return anchors, axes


def profile(mask):
    """SIX 'Every mask'. Angles 15,135,255 degrees mean A,C,B in k order."""
    eps = mp.mpf(1)/50
    sig = signs(mask)
    split = [k for k in PAIRS if sig[2*k] != sig[2*k+1]]
    whole = [k for k in PAIRS if k not in split]
    plus = [k for k in whole if sig[2*k] == 1]
    root = mp.sqrt(3)
    greatest = [root, mp.mpf(0), -root]
    least = [-mp.mpf(2), mp.mpf(3)/2, mp.mpf(2)]
    d = [mp.mpf(0) for k in PAIRS]
    if not split:
        if len(plus) == 1:
            t = greatest[plus[0]]
        else:
            t = least[next(k for k in whole if k not in plus)]
        values = [(t*t-1)*m for m in ((1+root*t)/2, -1, (1-root*t)/2)]
        lam = -(min(values[k] for k in plus)
                + max(values[k] for k in whole if k not in plus))/2
    elif len(split) == 1 and len(plus) == 1:
        i, j = split[0], plus[0]
        t = greatest[j]
        M = mp.mpf(1 if j == 1 else 4)
        lam = M/4
        d[i] = sig[2*i]*M/2
        d[j] = -d[i]
    else:
        b = [mp.mpf(0) for k in PAIRS]
        lam = sig[2*whole[0]]*eps if whole else mp.mpf(0)
        orientations = [sig[2*k] for k in split]
        if len(set(orientations)) == 1:
            t = orientations[0]
            for k in split:
                b[k] = 3*t*eps/len(split)
        elif len(split) == 2:
            t = 1
            for k in split:
                b[k] = (5 if sig[2*k] == 1 else -2)*eps
        else:
            t = sum(orientations)
            for k in split:
                b[k] = (2 if sig[2*k] == t else -1)*t*eps
        d = [v - eps*t for v in b]
    check(abs(sum(d)) < 100*mp.eps, 'd sum', mask)
    return t, lam, d


def listener(mask, j, a, chi, axes):
    t, lam, d = profile(mask)
    U = 3 + (t + j*mp.mpf('1e-6'))
    ell = -(lam - U**3*chi)/(6*U**2)
    z = [-a*sum(d[k]*axes[k][i] for k in PAIRS)/(9*U) for i in (0, 1)]
    return U, 1/(2*U) + a*ell, *z


def norm(x):
    return mp.sqrt(sum(i*i for i in x))


def difference(x, y):
    return tuple(i-j for i, j in zip(x, y))


def static_point(point, h, delta):
    u, v, x, y = point
    time = delta*(h*u + v/(2*h))
    tangent = (delta*(h*u - v/(2*h)), delta*y)
    line = delta*x
    angle = norm(tangent)
    sphere = (mp.sinc(angle)*tangent[0], mp.sinc(angle)*tangent[1], mp.cos(angle))
    optical = tuple(mp.exp(line)*c/2 for c in sphere)
    check(mp.mpf('0.25') < norm(optical) < 1, 'annulus', point)
    return time, (*tangent, line), sphere, optical


def static_times(source, receiver):
    t0, x, p, u = source
    t1, y, q, v = receiver
    # Use chord length on S^2, then Pythagoras with the line.
    arc = 2*mp.asin(norm(difference(p, q))/2)
    true = t0 - t1 + mp.hypot(arc, x[2]-y[2])
    flat = t0 - t1 + norm(difference(x, y))
    # Reconstruct from Euclidean annulus positions alone. The optical
    # length element squared is (d log r)^2 + dOmega^2.
    angle = mp.acos(sum(i*j for i, j in zip(u, v))/(norm(u)*norm(v)))
    optical = t0 - t1 + mp.hypot(angle, mp.log(norm(u)/norm(v)))
    return true, flat, optical


def wave_times(A, B, a, g):
    u, v, x, y = A
    U, V, X, Y = B
    w = mp.sqrt(a)
    slope = (1 + a*(X*X - Y*Y))/2
    c1, b1 = x*x + X*X, 2*x*X
    c2, b2 = y*y + Y*Y, 2*y*Y

    def action(s, flat):
        T = U - u + s
        longitudinal = 2*(V-v + slope*s)
        if flat:
            return ((x-X)**2 + (y-Y)**2)/T - longitudinal
        # x''=a*x and y''=-a*y. Integrate (x*x'+y*y')' on the minimiser.
        z = w*T
        return (w*((c1*mp.cosh(z)-b1)/mp.sinh(z)
                   + (c2*mp.cos(z)-b2)/mp.sin(z)) - longitudinal)

    def arrival(flat):
        high = mp.mpf('1e-4')
        low = -high
        if not (0 < U-u+low < U-u+high < 6 and action(low, flat) > 0 >
                action(high, flat)):
            raise ArithmeticError(('unbracketed', A, B, flat))
        for _ in range(84):
            mid = (low+high)/2
            if action(mid, flat) > 0:
                low = mid
            else:
                high = mid
        check(action(low, flat) >= 0 >= action(high, flat) and high-low < g/100,
              'root', A, B, flat)
        return (low+high)/2

    curved, flat = arrival(False), arrival(True)
    # A second flat check using the root of the exact quadratic in s.
    b = V-v + slope*(U-u)
    c = (V-v)*(U-u) - ((x-X)**2 + (y-Y)**2)/2
    quadratic = -2*c/(b+mp.sqrt(b*b-4*slope*c))
    check(abs(flat-quadratic) < g/100, 'flat quadratic', A, B)
    return curved, flat


def gap(row, mask):
    return min(row[i] for i in BITS if not mask >> i & 1) - max(
        row[i] for i in BITS if mask >> i & 1)


def verdict(burst):
    if len(burst) != 56 or any(len(row) != 6 or None in row for row in burst):
        return 'abstain'
    return 'exclude' if all(gap(row, m) > 0 for row, m in zip(burst, MASKS)) else 'no'


def check_losses(rows):
    # A common failure of the same compulsory slot each burst. Exercise
    # every possible missing location. The 335 other times are unchanged.
    for j in range(56):
        for i in BITS:
            failed = rows.copy()
            failed[j] = rows[j].copy()
            failed[j][i] = None
            outcomes = [verdict(failed) for _ in range(16)]
            check(outcomes == ['abstain']*16, 'partial burst', j+1, i)
    # Iterate the worst-case conditional bound with rational arithmetic.
    pending = Fraction(1)
    for _ in range(16):
        pending *= 1 - Fraction(1, 2)
    check(pending == Fraction(1, 65536), 'bounded shutter')
    print('  336 single-slot outages x 16, all must abstain. Shutter bound', pending)


def test(family, digits):
    mp.dps = digits
    static = family == 'product'
    if static:
        h, delta = 1000, mp.mpf('1e-10')
        a, chi = delta**2*h**2/2, -1
        g = mp.mpf('1e-5')*a*delta/h
    else:
        a, chi = mp.mpf('1e-12'), 0
        g = mp.mpf('1e-5')*a
    A, axes = sources(a)
    if static:
        A = [static_point(P, h, delta) for P in A]

    print(family, digits, 'dps, guard', mp.nstr(g, 6))
    rows, flats, jittered = [], [], []
    early, late, optical_error = [], [], []
    for j, mask in enumerate(MASKS, 1):
        B = listener(mask, j, a, chi, axes)
        if static:
            P = static_point(B, h, delta)
            values = [static_times(src, P) for src in A]
            optical_error.extend(abs(v[0]-v[2])/g for v in values)
        else:
            values = [wave_times(src, B, a, g) for src in A]
        row, flat = [v[0] for v in values], [v[1] for v in values]
        perturbed = []
        for i, s in enumerate(signs(mask)):
            signed = row[i]*s/g
            (early if s < 0 else late).append(signed)
            check(signed > 4, family, digits, j, mask, i, 'sign or guard', signed)
            perturbed.append(row[i] - s*g)
        check(gap(row, mask) > 8*g, family, digits, j, mask, 'gap')
        check(gap(perturbed, mask) > 6*g, family, digits, j, mask, 'jitter')
        rows.append(row)
        flats.append(flat)
        jittered.append(perturbed)
    check((len(early), len(late)) == (180, 156), 'profile counts')
    check(verdict(rows) == verdict(jittered) == 'exclude', 'ranking', family)
    check(verdict(flats) == 'no', 'flat negative control', family)
    if static:
        check(max(optical_error) < mp.mpf('0.01'), 'optical distance', digits)
        print('  max abs optical discrepancy/g', mp.nstr(max(optical_error), 12))
    else:
        print('  672 roots, final bracket width', mp.nstr(mp.mpf('2e-4')/2**84, 10),
              '(rounded)', 'required', mp.nstr(g/100, 10))
    for label, values in [('members', early), ('nonmembers', late),
                          ('gap', [gap(r, m)/g for r, m in zip(rows, MASKS)]),
                          ('jitter gap', [gap(r, m)/g for r, m in zip(jittered, MASKS)])]:
        print('  min', label, '/g', mp.nstr(min(values), 14))
    missed = [j for j, (r, m) in enumerate(zip(flats, MASKS), 1) if gap(r, m) <= 0]
    wrong = sum(t*s <= 0 for r, m in zip(flats, MASKS) for t, s in zip(r, signs(m)))
    print('  flat wrong signs at nominal cut', wrong, '/ 336. Lost strict prefixes',
          len(missed), '/ 56, rows', missed)
    flags = []
    for data in [rows, flats, jittered]:
        flags += [mp.sign(t) for r in data for t in r]
        flags += [mp.sign(gap(r, m)) for r, m in zip(data, MASKS)]
        flags += [mp.sign(r[i]-r[k]) for r in data for i, k in combinations(BITS, 2)]
        check(all(t is not None and mp.isfinite(t) for r in data for t in r),
              'all arrive', family)
    check_losses(rows)
    return flags, [t/g for data in (rows, flats, jittered) for r in data for t in r]


def flat_diagnostic():
    # Retrospective cross-check of the identical 48-row failure sets.
    # Independent of propagating the rays, inspect the leading order
    # 3U Q/a = P - U^3 (D + chi). The chi term is common within a row.
    mp.dps = 100
    root = mp.sqrt(3)
    D = [root/2, 0, -root/2]
    E = [mp.mpf('0.5'), -1, mp.mpf('0.5')]
    scores = []
    for j, mask in enumerate(MASKS, 1):
        t, lam, d = profile(mask)
        t += j*mp.mpf('1e-6')
        U = 3+t
        ranking = [(t*t-1)*(t*D[k]+E[k]) + lam + sign*(d[k]+t/50) - U**3*D[k]
                   for k in PAIRS for sign in (+1, -1)]
        scores.append(gap(ranking, mask))
    print('Retrospective leading-order bare flat pass rows',
          [i for i, v in enumerate(scores, 1) if v > 0],
          'min absolute gap in coefficient', mp.nstr(min(map(abs, scores)), 12))


def main():
    check(len(MASKS) == 56, 'masks')
    for family in ['product', 'wave']:
        first, y = test(family, 70)
        second, z = test(family, 100)
        check(first == second, 'precision disagreement', family)
        print('  max change in offsets/g between precisions',
              mp.nstr(max(abs(i-j) for i, j in zip(y, z)), 8))
    flat_diagnostic()
    print('P42 failures', len(FAILURES))
    for item in FAILURES:
        print('FAIL', *item)
    if FAILURES:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
