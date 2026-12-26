"""Estimate relative shape scores directly from weighted DES Y3 posterior samples.

This optional cross-check only needs the conservative DES/no-CMB-prior chain.
Run: python weyl_posterior_check.py PATH_TO_CHAIN
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp

from weyl_growth import MODEL_NAMES, Z, solve


def main():
    path = Path(sys.argv[1])
    with path.open() as handle:
        names = handle.readline().strip().lstrip("#").split()
    columns = [*(f"J_bin_bias--jhat{i}" for i in range(1, 5)), "weight"]
    data = np.loadtxt(path, usecols=[names.index(name) for name in columns])
    weights = data[:, -1]
    # Remove zero posterior weights before taking logarithms.
    samples = data[weights > 0, :-1]
    weights = weights[weights > 0]
    weights /= weights.sum()
    mean = weights @ samples
    centred = samples - mean
    covariance = (centred * weights[:, None]).T @ centred
    l = np.linalg.cholesky(covariance)
    whitened = np.linalg.solve(l, samples.T).T
    squared = np.sum(whitened**2, axis=1)
    log_weights = np.log(weights)
    print("bandwidth,LCDM,designer_1.2,designer_1.8")
    for width in (.30, .35, .45, .55):
        scores = []
        for model in MODEL_NAMES:
            direction = np.linalg.solve(l, solve(model)[0](Z))
            norm = direction @ direction
            projection = whitened @ direction

            def profile_score(A):
                distance2 = squared - 2*A*projection + A*A*norm
                return -2*logsumexp(log_weights - distance2/(2*width**2))

            amplitude = (weights @ projection)/norm
            sd = 1/np.sqrt(norm)
            grid = np.linspace(max(0, amplitude-5*sd), amplitude+5*sd, 61)
            i = np.argmin([profile_score(a) for a in grid])
            assert 0 < i < len(grid)-1
            refined = minimize_scalar(profile_score, method='bounded',
                                      bounds=(grid[i-1], grid[i+1]))
            scores.append(refined.fun)
        print(",".join([f"{width:.2f}", *(f"{s-scores[0]:.3f}" for s in scores)]))


if __name__ == "__main__":
    main()
