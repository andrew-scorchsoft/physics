"""K06: tune the floor so PBHs are all the dark matter, for several PBH-counting conventions.
M_H = 6.8e49 g (k/0.05)^-2 and Omega = 6.2e25 beta (M/g)^-1/2 (arXiv:2304.10903); f = integral dlnM Omega/0.264.
Writes tuned.json, used by the other scripts."""
import json, sys
import numpy as np
from scipy.special import erfc, erfcx
from model import solve, spectrum, slope

LK = np.linspace(24, 46, 111); DL = LK[1] - LK[0]
MH = 6.8e49*np.exp(-2*LK)
COEF = 6.2e25/0.264/np.sqrt(MH)

def var_zeta(P):
    """Band-pass window (x^2/2)exp(1 - x^2/2), x = kR: a low-pass one would count a peak again at every smaller R."""
    return np.array([np.sum(P*np.exp(4*(LK - l) + 2 - np.exp(2*(LK - l))))/4*DL for l in LK])

def var_comp(P):
    """Linear compaction, top-hat window, with the radiation-era transfer function; R = 1/k."""
    j = lambda x: 3*(np.sin(x) - x*np.cos(x))/x**3
    out = []
    for l in LK:
        x = np.exp(LK - l); W = j(x)*j(x/np.sqrt(3))
        out.append(16/81*np.sum(x**4*W**2*P)*DL)
    return np.array(out)

def invgauss_tail(nbar, a, t):
    """P(T > t) for first passage with drift a (in noise units), mean nbar."""
    r, L = np.sqrt(t), a*nbar
    u, w = (a*t - L)/r/np.sqrt(2), (a*t + L)/r/np.sqrt(2)
    return 0.5*np.exp(-u*u)*(erfcx(u) - erfcx(w))      # exp(2aL)erfc(w) = exp(-u^2)erfcx(w)

def counts(P, alpha, conv):
    """beta(M_H) for each convention, and the PBH mass in units of M_H it is counted at."""
    if conv.startswith('zeta'):                      # Gaussian zeta above a threshold
        return 0.5*erfc(float(conv[4:])/np.sqrt(2*var_zeta(P)))
    if conv.startswith('exp3'):                      # USR log map, tail exp(-3 zeta)
        zc = float(conv[4:]); return 0.5*erfc((1 - np.exp(-3*zc))/3/np.sqrt(2*var_zeta(P)))
    if conv.startswith('fpt'):                       # stochastic delta-N on the floor
        v = var_zeta(P); return invgauss_tail(v*alpha**2, alpha, v*alpha**2 + float(conv[3:]))
    if conv.startswith('comp'):                      # type-I compaction with critical collapse
        Cc = float(conv[4:]); v = var_comp(P)
        lc = 4/3*(1 - np.sqrt(1 - 1.5*Cc)); x = lc + (4/3 - lc)*(np.arange(4000) + .5)/4000
        mass = 4*np.maximum(x - 0.375*x*x - Cc, 0)**0.36
        with np.errstate(under='ignore'):
            return np.array([np.sum(mass*np.exp(-x*x/2/s)/np.sqrt(2*np.pi*s)) for s in v])*(x[1]-x[0])

def total(P, alpha, conv):
    fm = COEF*np.nan_to_num(counts(P, alpha, conv))
    return np.sum(fm)*2*DL, fm

NEND = {'exp31.0': 51.0, 'exp30.6': 51.0, 'fpt0.6': 51.0}   # earlier exit from the floor, to protect the gamma-ray limits; 54 otherwise

def build(sf, nend=54.0, ph1=0.86, w=0.002, kap=1.0, w2=1e-5):
    """Tune where the ramp starts (ph2) so inflation lasts nend e-folds after the pivot."""
    a, b = 0.007, 0.0125; lnV = None
    for _ in range(21):
        d = (a + b)/2; q = [ph1, w, sf, kap, ph1 + d, w2]
        m = solve(q, lnV); lnV = m['lnV0']
        if m['N'][-1] > nend: b = d
        else: a = d
    b = m['bg']; sig = np.exp(b[:, 3])/2/np.pi
    i = np.argmin(np.where((b[:, 0] < ph1 + .1), b[:, 1], 9))
    m['alpha'] = sf/sig[i]; m['sig'] = sig[i]; m['vmin'] = b[i, 1]/sig[i]
    return m

if __name__ == '__main__':
    want = sys.argv[1:] or ['zeta1.0', 'zeta0.6', 'exp31.0', 'exp30.6', 'fpt1.0', 'fpt0.6', 'comp0.5', 'comp0.42', 'comp0.587']
    try: res = json.load(open('tuned.json'))
    except OSError: res = {}
    print('conv      alpha  a^2/2  P_peak   lnk_pk M(g)     f_tot  f(<1e17g)  N_end lnk_end n_s     r        min speed/sigma')
    for conv in want:
        a, b = np.log(2e-6), np.log(4e-5)
        for _ in range(11):
            c = (a + b)/2; m = build(np.exp(c), NEND.get(conv, 54.0)); P = spectrum(m, LK)
            f, fm = total(P, m['alpha'], conv)
            if f > 1: a = c
            else: b = c
        ps = spectrum(m, [-.3, .3]); v0 = m['bg'][m['i0'], 1]; i = np.argmax(P)
        j = np.argmax(fm); lo = np.sum(fm[MH < 1e17])*2*DL
        print(f"{conv:9s} {m['alpha']:5.2f} {m['alpha']**2/2:6.1f} {P[i]:.2e} {LK[i]:6.2f} {MH[j]:.1e} {f:6.2f} {lo:.1e} {m['N'][-1]:6.1f} {m['lnaH'][-1]:6.1f} {1+np.log(ps[1]/ps[0])/.6:.4f} {8*v0**2:.4f} {m['vmin']:.2f}", flush=True)
        res[conv] = dict(q=list(m['q']), lnV0=m['lnV0'], alpha=m['alpha'], sigma=m['sig'])
    json.dump(res, open('tuned.json', 'w'), indent=1)
