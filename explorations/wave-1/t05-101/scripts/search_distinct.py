"""Search, not proof. Clocks whose transitions all have different frequencies, watched weakly without feedback.
All transitions must slow by the same fraction e. How small can the worst (scrambling)/(w sqrt(2e)) be made?
Uses second-order perturbation theory. Usage: python search_distinct.py [seconds per case, default 12]"""
import sys, time, warnings
import numpy as np
from scipy.optimize import minimize
from lib import generator
warnings.filterwarnings("ignore"); rng = np.random.default_rng(1)


def calc(x, d, m, cplx):
    E = np.r_[0, np.cumsum(np.exp(x[:d - 1]))]; E /= E[-1]; J = []
    for k in range(m):
        A = x[d - 1 + d * d * k:d - 1 + d * d * (k + 1)].reshape(d, d)
        J.append(np.tril(A) + np.tril(A, -1).T + 1j * cplx * (np.triu(A, 1) - np.triu(A, 1).T))
    D = generator(np.zeros((d, d)), J); w = np.subtract.outer(E, E).ravel(); up = [d * i + j for i in range(d) for j in range(i)]
    gap = w[up][:, None] - w[None, :]
    slow = np.where(abs(gap) > 1e-9, abs(D[up]) ** 2 / gap, 0).sum(1) / w[up]
    return E, slow, 2 * w[up] ** 2 * slow / D[up, up].real ** 2          # last one is 1/ratio^2


def cost(x, d, m, cplx, mu):
    _, e, q = calc(x, d, m, cplx)
    return np.log(np.sum(np.exp(-20 * np.clip(q, -3, 20)))) / 20 + mu * np.var(e) / (np.mean(e) ** 2 + 1e-30)


T = float(sys.argv[1]) if len(sys.argv) > 1 else 12
for d, m, cplx in ((2, 1, 1), (3, 1, 1), (3, 2, 1), (3, 4, 1), (4, 1, 0)):
    t0 = time.time(); best = (9, None)
    while time.time() - t0 < T:
        x = rng.normal(size=d - 1 + d * d * m)
        for mu in (1, 30, 3000, 1e5): x = minimize(cost, x, args=(d, m, cplx, mu), method="L-BFGS-B", options=dict(maxiter=300)).x
        E, e, q = calc(x, d, m, cplx)
        if min(e) > 0 and np.std(e) < 1e-2 * np.mean(e) and q.min() > 0: best = min(best, (1 / np.sqrt(q.min()), tuple(E.round(3))))
    print(f"{d} levels, {m} {'complex' if cplx else 'real'} jump(s): worst ratio can be pushed down to {best[0]:.4f}, at levels {best[1]}", flush=True)
