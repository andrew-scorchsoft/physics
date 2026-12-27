"""Referee: smallest margin found. Gaussian-window PS tunings, and the path-noise bound with a varying kappa:
f = exp(-int kappa) proves rate >= min[kappa s - S^2 kappa^2/2 + S^2 kappa'/2] for noise S(phi) over the whole range."""
import numpy as np
from rebuild import M, sds
from border import model
from noise_source import zn
from pbh_check import f_ps, lk
def vbound(m, sc):
    r = np.array([zn(l + m.l0, m.o, m.q, m.h, sc) for l in np.linspace(5, 52, 1401)])
    x = np.unique(np.concatenate([np.linspace(.2, .86, 20001), np.linspace(.86, m.q[4] + .002, 200001), np.linspace(m.q[4] + .002, m.o[-1, 0], 20001)]))
    sig = np.interp(x, m.o[:, 0], m.sig); s = np.array([sds(y, m.q)[0] for y in x]); S = np.interp(x, r[:, 0], r[:, 1])*sig**2
    loc = s*s/2/S; j = loc.argmin(); best = -9
    kj = s[j]/S[j]
    for c in (1., 1.5, 2., 2.5):
        k = np.minimum(c*kj, s/S); W = k*s - S*k*k/2 + S*np.gradient(k, x)/2; best = max(best, W.min())
    return loc.min(), best
if __name__ == '__main__':
    m = M('zeta1.0'); print('zeta1.0', [tuple(round(float(v), 1) for v in vbound(m, sc)) for sc in (.5, .1, .01)], '(smallest s^2/2S^2, varying-kappa bound)', flush=True)
    for dc in (.45, .55):
        a, b = np.log(3e-6), np.log(1e-5)
        for _ in range(8):
            c = (a + b)/2; mm = model(np.exp(c)); P = np.nan_to_num(mm.P(lk)); f = f_ps(P, dc, 'gauss')[0]
            if f > 1: a = c
            else: b = c
        print(f"Gaussian window dc={dc}: f={f:.2f} peak P={P.max():.3f} lambda_1={mm.a**2/2:.1f}; path noise", [tuple(round(float(v), 1) for v in vbound(mm, sc)) for sc in (.5, .1)], flush=True)
