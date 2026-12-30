"""Independent numerical tests of FREEZE.md (91228e79), OpenAI Codex.

Run with OPENBLAS_NUM_THREADS=1 python explorations/bond/holdout.py.
The real-space solver uses no Fourier data or pole estimates. Leading
exchange factorisation and a 1/r kernel are inputs to P65.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

CASES = ((2.2, 0.15), (0., -2.), (0., 0.30))
H = 1e-5
G = 1.4
GAPS = np.array([10., 15.])
PAIR = GAPS.sum()


def forecast(L, U, nu):
    t = 2 * (1 - np.cos(2 * np.pi * np.arange(L) / L))
    T = t[:, None, None] + t[None, :, None] + t[None, None, :]

    # This increasing form is regular across the pole of 1/(1-U I).
    def equation(b):
        return (b + nu) / (G**2 + U * (b + nu)) - np.mean(1 / (T + b))

    low = max(0., -nu)
    b = brentq(equation, max(low, 1e-15), 20., xtol=1e-15)
    R = 1 / (T + b)
    I = R.mean()
    den = 1 - U * I
    if not (b > low and den > 0):
        raise ValueError(f"no admissible root at {L=} {U=} {nu=}")
    Z = 1 / (1 + G**2 * np.mean(R**2) / den**2)
    d = Z * (0.30 - nu + U * (G * I / den)**2)
    return b, Z, d


def real_space(L, U, nu):
    # All L**3 sites, followed by m. Each hop wraps within its own axis.
    m = L**3
    sites = np.arange(m).reshape((L,) * 3)
    neighbours = [np.roll(sites, s, axis=a).ravel()
                  for a in range(3) for s in (-1, 1)]
    rows = np.r_[np.tile(sites.ravel(), 6), 0, m]
    cols = np.r_[np.concatenate(neighbours), m, 0]
    hopping = 0.6 + 0.4
    weights = np.r_[np.full(6*m, -hopping), G, G]
    shared = coo_matrix((weights, (rows, cols)), shape=(m+1, m+1)).tocsr()
    shared += diags(np.r_[np.full(m, 6*hopping), 0.])
    he = shared + diags(np.r_[-U, np.zeros(m-1), nu])
    vertex = shared + diags(np.r_[np.zeros(m), 0.30])
    return he, vertex


def bottom(matrix):
    start = np.random.default_rng(274).standard_normal(matrix.shape[0])
    values, vectors = eigsh(matrix, k=1, which="SA", v0=start, tol=0.)
    return values[0], vectors[-1, 0]**2


def charge(energy):
    return (energy(-H) - energy(H)) / (2 * H)


def solve_cells():
    obs, pred = [], []
    failures = []
    print("P64    L    U    nu      B_pred       Z_pred       d_pred"
          "      -d/B       d_meas      |errB|    |errZ|    |errd|"
          "    (0.30-nu)Z   d_count   d_scale")
    for L in (10, 16, 24):
        for i, (U, nu) in enumerate(CASES):
            b, z, d = forecast(L, U, nu)
            he, vertex = real_space(L, U, nu)
            rel, prob = bottom(he)
            E = PAIR + rel
            q = charge(lambda u: PAIR * (1-u) + bottom(he - u*vertex)[0])
            measured = q - E
            errors = abs(b + rel), abs(z - prob), abs(d - measured)
            count = charge(lambda u: PAIR * (1-u) + rel) - E
            ok = (d > 0.02 if i < 2 else d == 0.) and (
                measured > 0.02 if i < 2 else abs(measured) <= 3e-6)
            ok &= max(errors[:2]) <= 2e-8 and errors[2] <= 3e-6
            ok &= abs(count - b) <= 3e-6
            scale_text = ""
            if i == 0:
                scaled = charge(lambda u: PAIR * (1-u) + bottom(he - u*he)[0]) - E
                ok &= abs(scaled) <= 3e-6
                scale_text = f"{scaled: .3e}"
            if not ok:
                failures.append(("P64", L, U, nu))
            print(f"{'PASS' if ok else 'FAIL'}  {L}  {U:.1f} {nu:5.2f} "
                  f"{b:12.9f} {z:12.9f} {d:12.9f} {-d/b:10.6f} "
                  f"{measured:12.9f} " + " ".join(f"{e:9.3e}" for e in errors)
                  + f" {(0.30-nu)*z:11.8f} {count:11.8f} {scale_text}")
            if L == 24:
                obs.append((E, q))
                pred.append((b, z, d))
    return np.array(obs).T, np.array(pred).T, failures


def exchange(q, b, d):
    # A, B, three bare composites (before stores), reference.
    def free(gap):
        return charge(lambda u: gap * (1-u))

    observed = np.r_[free(10.), free(15.), q, free(7.)]
    forecast_q = np.r_[GAPS, PAIR - b + d, 7.]
    matrix = np.outer(observed, observed)
    row = matrix[0] + matrix[1] - matrix[2:5]
    col = (matrix[:, 0] + matrix[:, 1])[:, None] - matrix[:, 2:5]
    diff = np.outer(b-d, forecast_q)
    errors = [np.max(np.abs(res)) for res in
              (matrix - np.outer(forecast_q, forecast_q), row - diff, col - diff.T)]
    print("P65  measured matrix / G_*  [A, B, added, deep, aligned, reference]")
    print(np.array2string(matrix, precision=9))
    print("max absolute errors, matrix, row and column subtractions:",
          *(f"{e:.6g}" for e in errors))
    return [] if all(e <= 3e-4 for e in errors) else [("P65 exchange", errors)]


def bulk(E, q, d):
    topped = q + (30. - E)
    f = (d[0]/4 + d[1]/2) / 30
    print(f"P65  forecast f = {f:.12g}")
    failures = []
    for n in (12, 24):
        i, j, k = np.indices((n, n, n))
        types = np.choose((i + 2*j + 3*k) % 4, [0, 1, 1, 2])
        mixed = topped[types]
        aligned = np.full_like(mixed, topped[2])
        norm = 30. * n**3
        fraction = (mixed.sum() - aligned.sum()) / norm
        print(f"n={n} counts={np.bincount(types.ravel())} "
              f"f={fraction:.12g}  abs error={abs(fraction-f):.4g}")
        if not (f > 0 and fraction > 0 and abs(fraction - f) <= 1e-7):
            failures.append(("P65 mixture", n))
        x, y, z = (coord - (n-1)/2 for coord in (i, j, k))
        for r in (20*n, 80*n):
            distance = np.sqrt(x*x + y*y + (r-z)**2)
            reference = (aligned / distance).sum()

            def field(cells):
                return ((cells / distance).sum() - reference) / (norm/r)

            result = field(mixed)
            error = abs(result/f - 1)
            control = field(topped[np.full_like(types, 2)])
            print(f"  r={r:4d} field={result:.12g}  rel error={error:.6g}"
                  f"  all aligned={control:.3g}")
            if not (error <= 0.005 and abs(control) <= 1e-10):
                failures.append(("P65 field", n, r))
    return failures


if __name__ == "__main__":
    (E, q), (b, Z, d), misses = solve_cells()
    misses.extend(exchange(q, b, d))
    misses.extend(bulk(E, q, d))
    if misses:
        raise SystemExit(f"Misses: {misses}")
    print("P64 and P65 PASS (synthetic)")
