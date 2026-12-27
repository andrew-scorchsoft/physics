"""Referee: standard Press-Schechter in the smoothed density contrast, plus a direct stochastic delta-N tail.
PS: sigma^2(R) = (16/81) int dlnk (kR)^4 W^2 P, beta = 2 g/sqrt(2 pi) int_{dc} ... = g erfc(dc/sqrt2 sigma), M = g M_H, g = 0.2,
M(k) = 17 (g/0.2) (k/1e6 Mpc^-1)^-2 Msun, f = int dlnM (Omega_m/Omega_dm)(Meq/M)^1/2 beta, Meq = 2.8e17 Msun.
Real-space top hat is used with the radiation transfer function; Gaussian window without."""
import numpy as np, sys
from scipy.special import erfc
from rebuild import M, T, sds
MS = 1.989e33
lk = np.linspace(22, 50, 281); dl = lk[1] - lk[0]; k = .05*np.exp(lk)
def f_ps(P, dc, win, g=.2, two=True):
    v = []
    for l in lk:
        x = np.exp(lk - l)
        if win == 'gauss': W = np.exp(-x*x/2)
        else:
            j = lambda y: 3*(np.sin(y) - y*np.cos(y))/y**3
            W = j(x)*j(x/3**.5); W = np.where(x > 60, 0, W)
        v.append(16/81*np.sum(x**4*W*W*P)*dl)
    v = np.array(v); beta = g*erfc(dc/np.sqrt(2*v))*(1 if two else .5)
    m = 17*(g/.2)*(k/1e6)**-2; f = 1.19*np.sqrt(2.8e17/m)*beta
    F = np.sum(f)*2*dl; return F, np.sum(f*m)/max(np.sum(f), 1e-300)*MS, v.max()
if __name__ == '__main__':
    print("tuned for   | f_PBH by: PS top-hat dc=0.41, 0.45, 0.55 | Gaussian window dc=0.41, 0.45, 0.55 | mean mass (top-hat .45)")
    for c in sys.argv[1:] or T:
        P = np.nan_to_num(M(c).P(lk)); r = [f_ps(P, d, w) for w in ('th', 'gauss') for d in (.41, .45, .55)]
        print(f"{c:9s} | " + ' '.join(f'{a[0]:.1e}' for a in r[:3]) + ' | ' + ' '.join(f'{a[0]:.1e}' for a in r[3:]) + f' | {r[1][1]:.1e} g', flush=True)
