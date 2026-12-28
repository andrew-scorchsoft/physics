"""D175. Full joint POVM checks in the record basis. See OPTIMA.md."""
from math import comb, sqrt

import numpy as np
from scipy.optimize import minimize


def dual_problem(delta, e, sealed, mean):
    """Return the coefficient matrices of the dual slacks and the dual cost."""
    d = len(delta)
    eye = np.eye(d)
    # Block indices are (y, b). Start with the d diagonal coordinates of Y.
    diag = eye[:, :, None] * eye[:, None, :]
    basis = list(np.broadcast_to(diag[:, None], (d, d, d, d)))
    # Unrestricted off-diagonal coordinates, shared across y only if unsealed.
    for y_mask in (eye if sealed else [np.ones(d)]):
        for j, k in zip(*np.triu_indices(d, 1)):
            for z in ((1, 1j) if np.iscomplexobj(delta) else (1,)):
                a = z * np.outer(eye[j], eye[k])
                basis.append(y_mask[:, None, None] * (a + a.conj().T))
    cost = [1.] * d + [0.] * (len(basis) - d)
    # Multiplier for error on input x adds |x><x| to every wrong guess y.
    mult = [np.ones(d)] if mean else eye
    for weights in mult:
        basis.append((1 - eye)[:, :, None] * np.diag(weights))
        cost.append(e * weights.sum())
    a = np.repeat(np.array(basis)[:, :, None], 2, axis=2)
    offset = np.zeros_like(a[0])
    offset[:, 1] = -delta
    return a, offset, np.array(cost), len(mult)


def adj(a):
    return a.conj().swapaxes(-2, -1)


def solve(delta, e, sealed=False, mean=False):
    """Follow a log-det barrier on the dual and recover primal effects."""
    d = len(delta)
    a, offset, c, m = dual_problem(delta, e, sealed, mean)
    x = np.zeros_like(c)
    x[:d] = 2
    # Balance the initial linear penalty even for very small positive e.
    x[-m:] = 1/e

    # Impose no translation, permutation, spectral or rank assumptions.
    for mu in .1 * .2 ** np.arange(14):
        for _ in range(150):
            s = offset + np.einsum("i,iybjk->ybjk", x, a)
            lower = np.linalg.cholesky(s)
            assert np.min(x[-m:]) > 0
            w = np.linalg.inv(lower)
            b = w @ a @ adj(w)
            g = c / mu - b.trace(axis1=-2, axis2=-1).real.sum(axis=(1, 2))
            g[-m:] -= 1 / x[-m:]
            flat = b.reshape(len(c), -1)
            h = (flat @ adj(flat)).real
            h[-m:, -m:] += np.diag(x[-m:] ** -2)
            step = np.linalg.solve(h, -g)
            decrement = sqrt(-g @ step)
            if decrement < 1e-4:
                break
            # A damped Newton step stays strictly within the cone.
            x += step / (1 + decrement)
        else:
            raise ArithmeticError("Newton iteration")

    # First-order update of mu S^{-1}. Newton's equations restore the primal
    # equalities much more accurately than using the uncorrected inverse.
    correction = np.einsum("i,iybjk->ybjk", step, b)
    effects = mu * adj(w) @ (np.eye(d) - correction) @ w
    return check(delta, e, sealed, mean, x, effects)


def check(delta, e, sealed, mean, x, effects):
    """Rebuild the constraints independently. Check numerical feasibility."""
    d = len(delta)
    eye = np.eye(d)
    marginal = effects.sum(axis=1)
    assert np.max(np.abs(effects - adj(effects))) < 1e-11
    assert np.linalg.eigvalsh(effects).min() >= -1e-11
    assert np.max(np.abs(marginal.sum(axis=0) - eye)) < 1e-11
    if sealed:
        assert np.max(np.abs(marginal * (1 - eye))) < 1e-11
    errors = 1 - np.array([marginal[y, y, y].real for y in range(d)])
    assert (errors.mean() if mean else errors.max()) <= e + 1e-11
    low = np.trace(effects[:, 1].sum(axis=0) @ delta).real

    coeff = iter(x[d:])
    multiplier = np.full(d, x[-1]) if mean else x[-d:]
    assert multiplier.min() >= 0
    for y in range(d):
        if y == 0 or sealed:
            matrix = np.diag(x[:d]).astype(delta.dtype)
            for j in range(d):
                for k in range(j+1, d):
                    z = next(coeff)
                    if np.iscomplexobj(delta):
                        z += 1j * next(coeff)
                    matrix[j, k], matrix[k, j] = z, np.conj(z)
        reject = matrix + np.diag(multiplier * (1 - eye[y]))
        assert np.linalg.eigvalsh(reject).min() >= -1e-11
        assert np.linalg.eigvalsh(reject - delta).min() >= -1e-11
    high = x[:d].sum() + e * multiplier.sum()
    assert -1e-10 <= high - low < 2e-8, (low, high)
    return low, high


def endpoint(d, e):
    if d == 1:
        return 0
    z = min(1, e * d**2 / (2 * (d-1)))
    return (1 - 1/d) * sqrt(z * (2-z))


def witness(d, e):
    r = min(e, 1 - 1/d)
    half = (d-2) * r / (2 * (d-1))
    return half + sqrt(half**2 + r * (1-r))


def reduced(p, e):
    """Separate, small optimiser for the Fourier formula, using all d angles."""
    weight = p - 1/len(p)

    def slack(t):
        return np.sin(t).mean()**2 + np.cos(t).mean()**2 + e - 1

    def derivative(t):
        return 2/len(t) * (np.sin(t).mean()*np.cos(t) - np.cos(t).mean()*np.sin(t))

    result = minimize(lambda t: -weight @ np.sin(t)**2, np.full(len(p), np.pi/4),
                      jac=lambda t: -weight * np.sin(2*t), method="SLSQP",
                      constraints=dict(type="ineq", fun=slack, jac=derivative),
                      bounds=[(0, np.pi/2)] * len(p), options=dict(ftol=1e-13))
    assert result.success and slack(result.x) > -1e-10
    return -result.fun


def run():
    gaps = []

    def compare(name, delta, e, predicted, sealed=False, mean=False):
        low, high = solve(delta, e, sealed, mean)
        print(f"{name:15s} {len(delta):2d} {e:.6f}  {low:.10f}  {high:.10f}  {predicted:.10f}")
        assert low - 1e-11 <= predicted <= high + 1e-11
        gaps.append(high - low)

    print("case             d e         primal        dual          formula")
    for d in (2, 3, 5, 8):
        delta = (np.ones((d, d)) - np.eye(d)) / d
        for e in (.003, .1, 2*(d-1)/d**2, .92):
            compare("endpoint", delta, e, endpoint(d, e))
            compare("sealed", delta, e, witness(d, e), sealed=True)
    d = 8
    delta = (np.ones((d, d)) - np.eye(d)) / d
    compare("near zero", delta, 1e-6, endpoint(d, 1e-6))
    compare("sealed tiny", delta, 1e-6, witness(d, 1e-6), sealed=True)
    compare("sealed plateau", delta, 1 - 1/d, witness(d, 1 - 1/d), sealed=True)

    d = 4
    delta = (np.ones((d, d)) - np.eye(d)) / d
    compare("endpoint mean", delta, .02, endpoint(d, .02), mean=True)
    compare("sealed mean", delta, .02, witness(d, .02), sealed=True, mean=True)

    for n, v, e in [(2, 0, .01), (2, .25, .01), (3, .6, .005),
                    (3, .8, .11), (3, .6, .45)]:
        one = np.array([[1, v], [v, 1]]) / 2
        rho = np.array([[1.]])
        p = np.array([1.])
        for _ in range(n):
            rho = np.kron(rho, one)
            p = np.kron(p, [(1+v)/2, (1-v)/2])
        delta = rho - np.eye(2**n) / 2**n
        compare(f"product v={v}", delta, e, reduced(p, e))

    p = np.array([.03, .15, .4, .27, .15])
    d = len(p)
    u = np.fft.fft(np.eye(d), norm="ortho")
    delta = (u * p) @ adj(u) - np.eye(d)/d
    compare("complex cyclic", (delta + adj(delta))/2, .06, reduced(p, .06))

    n = 3
    d = 2**n
    weight = [x.bit_count() for x in range(d)]
    delta = (np.equal.outer(weight, weight) - np.eye(d)) / d
    sizes = [comb(n, k) for k in range(n+1)]
    e = .04
    per_word = sum(m * endpoint(m, e) for m in sizes)/d
    compare("phase averaged", delta, e, per_word)
    # A negative control. The two singleton words need no error budget.
    pooled = .75 * endpoint(3, e/.75)
    compare("phase, mean", delta, e, pooled, mean=True)
    assert pooled > per_word + .02
    print(f"{len(gaps)} cases, largest primal-dual gap {max(gaps):.3g}")


if __name__ == "__main__":
    run()
