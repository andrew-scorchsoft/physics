"""Size for ANY spin mix with Newton's pull at small Q: use spin>=4 pairs only (safe for non-linear gravity) and the
least-over-mixes factor 0.75 from more_checks.py B (least/trace-only ran from 0.77 to 0.84 there)."""
import numpy as np, finite_age as fa
from numpy.polynomial.legendre import legval
c, w = fa.c, fa.w
def Phi4(y):
    b2 = 1 - 4/y**2; X = 16/(y*y*(1 - b2*c*c)) - 2
    for l in (0, 2):
        P = legval(c, [0]*l + [1]); X = X - P*(w@(X*P))*(2*l + 1)/2
    return .75*.5*np.sqrt(b2)/(8*np.pi)*(w@X**2)/2
full = fa.Phi_X2
for y in (2.1, 2.4, 4, 10): print(f'M={y}m: spin>=4 share of trace-only rate {Phi4(y)/.75/full(y):.1e}')
fa.Phi_X2 = Phi4
for L, n in ((1., '1 m'), (1e-4, '0.1 mm')):
    for b in (6.24e-5, 5.8e-7):
        for nm, m in (('pion', 1.35e8), ('electron', 5.11e5)):
            K = fa.solve(m, b, L=L/fa.hbc); print(f'{nm:8s} kicks 52 um-{n}, budget {b:.1e}: K = {K:.2e} eV, boost at 52 um {K/2*fa.l:.1e}')
K = fa.T0/(1/fa.hbc)**2
for T, n in ((1, 'age'), (42, '100 Mpc'), (4.2e5, '10 kpc')):
    print(n, 'log10 overshoot, M<4m, kicks to 1 m:', {nm: round(float(np.log10(fa.eVcm3(fa.eps(m, K/T, ymax=4))/6.24e-5)), 1) for nm, m in (('pion', 1.35e8), ('electron', 5.11e5))})
