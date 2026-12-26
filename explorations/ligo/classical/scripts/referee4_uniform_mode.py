"""Referee 4: a second proof of Theorem 1, tested by noise trajectories.

Loss (1) equals the average over white noise xi(x,t) of random phases
exp(-i int xi m). Split xi in the ball into its mean and the rest. The mean
multiplies the total mass M, so it's one number: the same phase whatever the
inside does. When the balls are apart the two means are independent, so their
average is exactly exp(-2 kap M^2/V t), and what is left is a legal evolution.
Check: B(t) = factor * B'(t), with B' using the density minus its ball average.
"""
import numpy as np
from scipy.linalg import expm
rng = np.random.default_rng(1); n, kap = 4, .6
m = np.eye(n)                                     # one particle in n cells, M=1, V=n
N = np.diag((m**2).sum(1)); N0 = np.diag(((m-1/n)**2).sum(1))
v = rng.normal(size=n)+1j*rng.normal(size=n); v /= np.linalg.norm(v); B = np.outer(v, v.conj()); C = B.copy(); t = 0
for _ in range(200):
    a, b = (rng.normal(size=(2, n, n))+1j*rng.normal(size=(2, n, n))); H1, H2 = 9*(a+a.conj().T), 9*(b+b.conj().T); dt = .01
    B = expm((-1j*H1-kap*N)*dt)@B@expm((1j*H2-kap*N)*dt); C = expm((-1j*H1-kap*N0)*dt)@C@expm((1j*H2-kap*N0)*dt); t += dt
print('B = factor x B\' to', np.abs(B-np.exp(-2*kap*t/n)*C).max()/np.abs(B).max(), '; |tr B\'| =', abs(np.trace(C)), '<= 1')
