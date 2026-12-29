"""P38. Independent deterministic check of PLANE-RETEST.md (OpenAI Codex).

Run with Python 3 and mpmath. Sites use (t,x,y,z) and zero-based anchor numbers.
No input data. No tests of comparisons between witnesses.
"""
from itertools import combinations, product
from collections import Counter
from mpmath import mp

mp.dps = 80
I = range(5)
MASKS = [S for k in (2, 3, 4) for S in combinations(I, k)]
SETTINGS = [(20, 500, '1e-8'), (20, 500, '1e-9'),
            (24, 400, '1e-7'), (24, 400, '1e-10')]


def move(A, H, a):
    return tuple(x + a*h for x, h in zip(A, H))


def setup(n):
    theta = [mp.pi/n + 2*mp.pi*i/5 for i in I]
    X, H = [list(map(fun, theta)) for fun in (mp.cos, mp.sin)]
    A, shift = [], []
    for x, h in zip(X, H):
        r = h**4/12 + h*h/6
        A.append((0, x, 0, h))
        shift.append((h**3/6, r*x, -x*h/3, r*h))
    rows = []
    for S, branch in product(MASKS, (-1, 1)):
        f = [-1 if i in S else 1 for i in I]
        Z = 2*mp.fsum(f[i]*mp.expj(2*theta[i]) for i in I)/5
        s = mp.cot(mp.arg(Z)/2)
        t = branch*mp.sqrt(1+s*s)
        m = (1+s*s)/(6*abs(Z))
        B = (t, 0, s, 0)
        # Project the mismatch before shifting the witness onto 1, cos and sin.
        mismatch = []
        for i in I:
            x, h = X[i], H[i]
            tau, dx, eta, dz = shift[i]
            raw = (t+h)**2*(x*x-s*s)/6 + 2*(t*tau + x*dx + h*dz - s*eta)
            mismatch.append(raw - m*f[i])
        W = (mp.fsum(mismatch)/(10*t), mp.fdot(X, mismatch)/5,
             0, mp.fdot(H, mismatch)/5)
        rows.append((S, branch, f, B, W, m))
    return A, shift, rows


def flat(A, B):
    dt, dx, dy, dz = (b-a for a, b in zip(A, B))
    return dx*dx + dy*dy + dz*dz - dt*dt


def u(A):
    return (A[0]-A[3])/mp.sqrt(2)


def straight(A, B, a):
    def mean_square(p, q):
        return (p*p + p*q + q*q)/3
    return flat(A, B) + a*(u(B)-u(A))**2 * (
        mean_square(A[1], B[1]) - mean_square(A[2], B[2]))


def interval(A, B, a, period):
    # Bounds for both profiles from TILTED. The largest |u| is at an endpoint.
    q = a*(u(B)-u(A))**2
    radius2 = max(P[1]**2 + P[2]**2 for P in (A, B))
    phase = max(abs(u(A)), abs(u(B)))/period
    assert 0 < q <= mp.mpf('0.5') and phase < mp.pi
    F = straight(A, B, a)
    lo = F - 2*q*q*radius2
    error = q*radius2*(1-mp.cos(phase))
    return (lo, F), (lo-error, F+error)


def exact(A, B, a):
    dt, dz = B[0]-A[0], B[3]-A[3]
    z = mp.sqrt(a)*abs(u(B)-u(A))
    def component(p, q, C, S):
        return z*((p*p+q*q)*C(z)-2*p*q)/S(z)
    return (component(A[1], B[1], mp.cosh, mp.sinh)
            + component(A[2], B[2], mp.cos, mp.sin) + dz*dz - dt*dt)


def shooting(A, B, a):
    # Independent power series for X'' = k X. Propagate the two initial
    # conditions, solve for initial slope and use the boundary term [X X'].
    du = u(B)-u(A)
    dv = (B[0]+B[3]-A[0]-A[3])/mp.sqrt(2)
    action = -2*du*dv
    for j, sign in [(1, 1), (2, -1)]:
        k = sign*a*du*du
        x, y = A[j], B[j]
        def flow(initial, slope):
            coeff = [initial, slope]
            for l in range(2, 33):
                coeff.append(k*coeff[-2]/(l*(l-1)))
            return mp.fsum(coeff), mp.fdot(range(len(coeff)), coeff)
        p, dp = flow(x, 0)
        r, dr = flow(0, 1)
        slope = (y-p)/r
        action += y*(dp+slope*dr)-x*slope
    return action


def lab_control():
    # Three slices. Check that even suppressed routes are timelike.
    anchors = [(0, mp.mpf(i)/5, 0, 0) for i in I]
    assert all(flat(A, B) > 0 for A, B in combinations(anchors, 2))
    routes = Counter()
    for j, S in enumerate(MASKS):
        for branch in (-1, 1):
            B = (2*branch, 0, mp.mpf(j)/25, 0)
            for i, A in enumerate(anchors):
                available = flat(A, B) < 0 and branch*(u(B)-u(A)) > 0
                recorded = available and i in S
                assert available and recorded == (i in S)
                routes[recorded] += 1
    assert routes == {True: 140, False: 110}
    print('Lab control: 250 available, 140 retained, 110 suppressed.')


def check(n, period, amplitude):
    a = mp.mpf(amplitude)
    base, shift, rows = setup(n)
    anchors = [move(A, V, a) for A, V in zip(base, shift)]
    tests, errors, orientation = [], [], []
    for S, branch, f, B0, W, m in rows:
        B = move(B0, W, a)
        for i, A in enumerate(anchors):
            key = (S, branch, i)
            # Differentiate the moving-endpoint integral, independently of raw.
            def F(b):
                return straight(move(base[i], shift[i], b), move(B0, W, b), b)
            errors.append((abs(mp.diff(F, 0)-m*f[i]), key))
            orientation.append((branch*(u(B)-u(A)), key))
            tests.append((A, B, f[i], key))
    assert len(rows) == 50 and len(tests) == len({z[3] for z in tests}) == 250
    tests += [(anchors[i], anchors[j], 1, (i, j)) for i, j in combinations(I, 2)]
    assert len(tests) == 260
    margins = {'cross': [], 'anchor': []}
    discrepancies, misses, failed = [], [], []
    for A, B, f, key in tests:
        cross = len(key) == 3
        scale = a if cross else 1
        (lo, hi), (clo, chi) = interval(A, B, a, period)
        D, independent = exact(A, B, a), shooting(A, B, a)
        discrepancies.append((abs(D-independent), key))
        signed = f*D/scale
        bound = min(f*lo, f*hi)/scale
        cosine = min(f*clo, f*chi)/scale
        margins['cross' if cross else 'anchor'].append((signed, bound, cosine, key))
        if not (lo <= D <= hi and lo <= independent <= hi
                and signed > (mp.mpf('0.08') if cross else 0)
                and bound > 0 and cosine > 0):
            failed.append((key, signed, bound, cosine))
        if cross and f*flat(A, B) <= 0:
            misses.append(key)
    failed += [('derivative', k, e) for e, k in errors if e > mp.mpf('1e-25')]
    failed += [('orientation', k, v) for v, k in orientation if v <= 0]
    print('offset pi/%s  cosine u/%s  a=%s' % (n, period, amplitude))
    print('  max derivative error', mp.nstr(max(errors)[0], 8),
          ' max shooting difference', mp.nstr(max(discrepancies)[0], 8),
          ' min oriented du', mp.nstr(min(orientation)[0], 12))
    for name, records in margins.items():
        for j, field in enumerate(('exact', 'constant bound', 'cosine bound')):
            value, key = min((r[j], r[-1]) for r in records)
            print(' ', name, field, mp.nstr(value, 15), key)
    print('  flat misses', len(misses), 'example', misses[:1], 'failures', failed)
    return not failed and bool(misses) and max(discrepancies)[0] < mp.mpf('1e-50')


if __name__ == '__main__':
    lab_control()
    checks = [check(*setting) for setting in SETTINGS]
    if not all(checks):
        raise SystemExit('P38 or independent numerical cross-check failed')
    print('PASS')
