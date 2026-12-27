"""Referee: retune with a linear PS count, then lower the floor to the eternal border (min s/sigma = sqrt 6), at fixed total e-folds."""
import numpy as np
from rebuild import M, T, sds
from pbh_check import f_ps, lk
def model(sf, N=54.):
    a, b = .86 + .003, .86 + .014
    for _ in range(24):
        c = (a + b)/2; q = [.86, .002, sf, 1., c, 1e-5]; m = M('zeta1.0', q=q)
        if m.o[-1, 1]**2 < 2 or m.N[-1] > N: b = c
        else: a = c
    j = np.argmin(abs(m.o[:, 0] - .865)); m.a = min(sds(y, m.q)[0] for y in np.linspace(.86, c, 40001))/m.sig[j]; m.S = m.sig[j]; return m
if __name__ == '__main__':
    for win, dc in (('th', .45), ('th', .55), ('gauss', .45)):
        a, b = np.log(5e-6), np.log(5e-5)
        if win == 'gauss': a = np.log(3e-6)
        for _ in range(11):
            c = (a + b)/2; m = model(np.exp(c)); P = np.nan_to_num(m.P(lk)); f, mass, _v = f_ps(P, dc, win)
            if f > 1: a = c
            else: b = c
        print(f"PS {win} dc={dc}: f={f:.2f}, peak P={P.max():.4f}, mass {mass:.1e} g, min s/sigma={m.a:.2f}, lambda_1 = {m.a**2/2:.0f}", flush=True)
    a, b = np.log(1e-6), np.log(1e-5)
    for _ in range(12):
        c = (a + b)/2; m = model(np.exp(c))
        if m.a > 6**.5: b = c
        else: a = c
    P = np.nan_to_num(m.P(lk)); w = (m.o[:, 0] > .86) & (m.o[:, 0] < m.q[4] + .01)
    print(f"border: min s/sigma={m.a:.3f}, slowest speed/sigma={(m.o[w,1]/m.sig[w]).min():.2f}, peak P={P.max():.3f}; f_PBH linear PS:", ' '.join(f"{w} {d}: {f_ps(P, d, w)[0]:.1e}" for w in ('th', 'gauss') for d in (.41, .45, .55)))
