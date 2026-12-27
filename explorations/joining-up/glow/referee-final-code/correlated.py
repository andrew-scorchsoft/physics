"""Final referee, check 1.  A hole in the setting: extra noise that is CORRELATED with the record.

One momentum p, one real direction, real response F (Einstein's at timelike p, for example).  T, T' = the two histories.
Record: phi = F (T+T')/2 + m.  Force on matter: phi + chi.  Var m = M, Var chi = D, Cov(m, chi) = c.
Joint weight of (T, T', phi) = E over chi of delta(phi - ...) exp(i (T-T')(phi+chi)).
We test the kernel in (T, T') at several fixed phi by its eigenvalues on a grid, and read off N = Var(m+chi) = M+D+2c.
Closed form from the referee's own algebra: positive if and only if D - c^2/M - F^2/(4M) >= 0.
Run: python correlated.py   (1 s)"""
import numpy as np
g = np.linspace(-1, 1, 41); T, Tp = np.meshgrid(g, g, indexing='ij')
def least(M, D, c, F):
    out = 9.
    for phi in (-1., 0., .7):
        mean = phi-F*(T+Tp)/2                              # the value of m that this phi means
        w = np.exp(-mean**2/(2*M)+1j*(T-Tp)*(phi+c/M*mean)-(D-c*c/M)*(T-Tp)**2/2)
        e = np.linalg.eigvalsh((w+w.conj().T)/2); out = min(out, e[0]/e[-1])
    return out
F = 1.
print(" M      D        c      N=M+D+2c   least eigenvalue/largest   (F = 1; floor claimed: N >= 1)")
for M, D, c in ((.5, .5, 0.), (.5, .45, 0.), (.4, .4, 0.), (5, 5.05, -5.), (50, 50.005, -50.), (500, 500.0005, -500.)):
    print(f"{M:5} {D:9} {c:7} {M+D+2*c:10.4f}   {least(M, D, c, F): .1e}   closed form {D-c*c/M-F*F/4/M: .4f}")
rng = np.random.default_rng(3); bad = 0
for _ in range(3000):
    M = 10**rng.uniform(-1, .5); D = 10**rng.uniform(-1, .5); c = rng.uniform(-1, 1)*np.sqrt(M*D); s = D-c*c/M-F*F/4/M
    if abs(s) > .15: bad += (least(M, D, c, F) > -1e-9) != (s > 0)
print("closed form disagrees with the matrices in", bad, "of 3000 random cases (skipping near-ties)")
