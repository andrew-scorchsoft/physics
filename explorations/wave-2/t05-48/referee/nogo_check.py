"""Referee's numerical check of the added argument in REFEREE.md: the d=5 ball with its coupling has no quantum model
in which the coupling is a Hamiltonian sigma_z x h/2 and every ball effect is a quantum effect.

In such a model the ball's transverse directions give matrices g1, g2 with g g* = T+^2 and g* g = T-^2 for every unit complex
combination, so g1 g2* = 0. Minimise the violation over N x N matrices, with T+ = T- = 1 by rescaling, for N up to 6."""
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(0)
for k in (1, 2):
    for N in (1, 2, 3, 4, 6):
        def f(p):
            g = (p[:k * N * N] + 1j * p[k * N * N:]).reshape(k, N, N)
            s = 0
            for a in range(k):
                for b in range(k):
                    t = np.eye(N) * (a == b)
                    s += (abs(g[a] @ g[b].conj().T - t)**2).sum() + (abs(g[a].conj().T @ g[b] - t)**2).sum()
            return s / N
        print(f'd={2*k+1}, matrix size {N}: smallest violation', f'{min(minimize(f, rng.normal(size=2*k*N*N)).fun for _ in range(4)):.1e}')
