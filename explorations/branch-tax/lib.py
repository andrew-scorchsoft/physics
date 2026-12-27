"""Shared fitter. Model: P(right answer) = exp(-eta), eta linear in the parameters.
Because every circuit in a setting has the same N and G, a setting's total count is sufficient;
resampling circuits gives new totals. All fits are batched Fisher-scoring over replicates."""
import numpy as np

def fit(X, k, n, offset=0., prior=None, iters=60):
    """X: (S,P). k: (...,S) successes, n: (S,) or (...,S). offset broadcast to k.
    prior: (P,) array of prior precisions (parameters with a zero-mean Gaussian prior), or None.
    Returns beta (...,P), cov (...,P,P), and -2 log-lik (deviance vs saturated)."""
    k = np.asarray(k, float); n = np.broadcast_to(np.asarray(n, float), k.shape)
    off = np.broadcast_to(offset, k.shape)
    P = X.shape[1]; pr = np.zeros(P) if prior is None else np.asarray(prior, float)
    ph = np.clip((k + .5) / (n + 1), 1e-6, 1 - 1e-6)
    eta = -np.log(ph)
    for it in range(iters):
        p = np.exp(-eta); w = n * p / (1 - p)               # Fisher information for eta
        z = eta - (k / n - p) / p                            # working response
        A = np.einsum('si,...s,sj->...ij', X, w, X) + np.diag(pr)
        b = np.einsum('si,...s->...i', X, w * (z - off))
        beta = np.linalg.solve(A, b[..., None])[..., 0]
        new = np.clip(off + beta @ X.T, 1e-6, 30)
        done = np.max(np.abs(new - eta)) < 1e-11; eta = new
        if done: break
    p = np.exp(-eta); ps = np.clip(k / n, 1e-12, 1 - 1e-12)
    dev = 2 * np.sum(k * np.log(ps / p) + (n - k) * np.log((1 - ps) / (1 - p)), -1) + np.sum(pr * beta**2, -1)
    return beta, np.linalg.inv(A), dev

def boot_counts(rng, kc, B):
    """kc: list over settings of per-circuit success counts. Resample circuits within each setting."""
    return np.stack([k[rng.integers(0, len(k), (B, len(k)))].sum(1) for k in kc], 1)

def limits(e, s):
    return e + 1.645 * s, max(e, 0) + 1.645 * s

def design1(N, G):
    return np.stack([N, G, G * (N - 40) / 16], 1).astype(float)
