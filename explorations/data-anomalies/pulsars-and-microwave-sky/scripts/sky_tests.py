"""Microwave sky tests: spectra (S..) and maps (M..). Same usage as pulsar_tests.py.
Run `python sky_tests.py prepare` once to shrink the maps to 1 degree resolution, HEALPix nside 64."""
import sys, os
import numpy as np
import healpy as hp
from scipy import stats
from common import *

NSIM = 1000
SP = os.path.join(DATA, 'spec')
COS = SP + '/COM_PowerSpect_CMB-'
TH = np.loadtxt(COS + 'base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt')   # l TT TE EE BB PP
R0 = lambda k: np.random.default_rng([SEED, 1000 + k])


# ---------- spectra ----------
def planck(sp='TT'):
    a = np.loadtxt(COS + f'{sp}-full_R3.01.txt'); a = a[(a[:, 0] >= 30) & (a[:, 0] <= (2500 if sp == 'TT' else 1996))]
    l = a[:, 0].astype(int); return l, (a[:, 1] - TH[l - 2, dict(TT=1, TE=2, EE=3)[sp]]) / (.5 * (a[:, 2] + a[:, 3]))


def act(f): a = np.loadtxt(f'{SP}/act/binning_20/{f}.dat'); return a


def _blockperm(l, z, f, r, n=2000, width=20):
    """Null for unbinned multipoles: flip the sign of whole 20-wide blocks, keeping short-range coupling."""
    b = l // width; u, i = np.unique(b, return_inverse=True)
    return np.array([f(z * r.choice([-1, 1], len(u))[i]) for _ in range(n)])


def two(x, null): c = np.median(null); return (1 + np.sum(np.abs(null - c) >= abs(x - c))) / (1 + len(null))
def upper(x, null): return (1 + np.sum(null >= x)) / (1 + len(null))


def S01(h):
    'Planck temperature spectrum: even multipoles against odd ones, l=30-2500'
    l, z = planck(); k = split_ell(l, h); l, z = l[k], z[k]; s = np.where(l % 2, -1, 1)
    f = lambda z: np.sum(s * z) / np.sqrt(len(z)); x = f(z); n = _blockperm(l, z, f, R0(1)); r = R0(101)
    n = np.array([f(z[np.argsort(l // 20 + r.random(len(l)))]) for _ in range(2000)])
    return x, two(x, n), f'even minus odd {np.mean(z[s>0])-np.mean(z[s<0]):+.3f} error bars'


def S02(h):
    'Planck temperature spectrum: repeating pattern every m multipoles, best of m=3..12'
    l, z = planck(); k = split_ell(l, h); l, z = l[k], z[k]; z = z - z.mean()
    f = lambda z: max((np.sum(np.bincount(l % m, z, m) ** 2 / np.bincount(l % m)) - (m - 1) * z.var()) / np.sqrt(2 * (m - 1)) for m in range(3, 13))
    x = f(z); r = R0(2); n = np.array([f(z[np.argsort(l // 20 + r.random(len(l)))]) for _ in range(2000)]); return x, upper(x, n), 'max over 10 periods'


def S03(h):
    'Planck temperature spectrum: prime-numbered multipoles against odd non-primes'
    l, z = planck(); k = split_ell(l, h) & (l % 2 == 1); l, z = l[k], z[k]
    pr = np.array([all(n % d for d in range(3, int(n ** .5) + 1, 2)) for n in l])
    f = lambda z: z[pr].mean() - z[~pr].mean(); x = f(z); r = R0(3)
    n = np.array([f(z[np.argsort(l // 20 + r.random(len(l)))]) for _ in range(2000)]); return x, two(x, n), f'difference {x:+.3f} error bars, {pr.sum()} primes'


def S04(h):
    'Planck and ACT temperature spectra: do the two leftovers wiggle at a shared rate? Best of 60 rates in l'
    a = act('combined/fg_subtracted_TT'); lb = a[:, 0]; k = (lb < 2300); a = a[k]; lb = lb[k]
    l, z = planck(); full = np.loadtxt(COS + 'TT-full_R3.01.txt'); fl = full[:, 0].astype(int)
    D = np.zeros(len(lb)); E = D.copy()
    for i, c in enumerate(lb):
        j = np.abs(fl - c) <= 10; w = full[j, 2] ** -2; res = full[j, 1] - TH[fl[j] - 2, 1]; D[i] = np.sum(w * res) / w.sum(); E[i] = w.sum() ** -.5
    t = np.array([TH[int(c) - 12:int(c) + 9, 1].mean() for c in lb]); x1 = D / E; y1 = (a[:, 1] - t) / a[:, 2]
    k = split_ell(lb, h); lb, x1, y1 = lb[k], x1[k], y1[k]
    for v in (x1, y1): v -= np.polyval(np.polyfit(lb, v, 2), lb)
    per = np.linspace(1 / 1500, 1 / 60, 60); F = np.exp(2j * np.pi * np.outer(per, lb))
    f = lambda y: np.max(np.real(F @ x1 * np.conj(F @ y))) / len(lb)
    x = f(y1); r = R0(4); n = np.array([f(r.permutation(y1) * r.choice([-1, 1])) for _ in range(5000)])
    j = np.argmax(np.real(F @ x1 * np.conj(F @ y1))); return x, upper(x, n), f'best spacing {1/per[j]:.0f}; plain correlation {np.corrcoef(x1,y1)[0,1]:.2f}, {len(lb)} bins'


def S05(h):
    'Do Planck temperature and polarisation leftovers share sign? TT with EE'
    l, z = planck(); l2, z2 = planck('EE'); m = l <= 1996; l, z = l[m], z[m]; k = split_ell(l, h); l, z, z2 = l[k], z[k], z2[k]
    f = lambda y: np.mean(z * y) / (z.std() * y.std()); x = f(z2); n = _blockperm(l, z2, f, R0(5)); return x, two(x, n), f'correlation {x:+.3f}'


def S06(h):
    'ACT EB twist: does the size of the polarisation rotation differ between 90 and 150 GHz?'
    r = []
    for q in ('90x90', '150x150'):
        a = act(f'freqs/{q}_EB'); C = np.load(f'{SP}/act/binning_20/freqs/cov_{q}_EB.npy'); k = split_ell(a[:, 0], h) & (a[:, 0] < 3500)
        t = np.array([(TH[min(int(c) - 2, 2506), 3] if c < 2500 else 0) - (TH[min(int(c) - 2, 2506), 4] if c < 2500 else 0) for c in a[:, 0]]); k &= t > 0
        Ci = np.linalg.inv(C[np.ix_(k, k)]); d, t = a[k, 1], t[k]; v = 1 / (t @ Ci @ t); r.append((np.degrees(t @ Ci @ d * v) / 2, np.degrees(v ** .5) / 2))
    z = (r[0][0] - r[1][0]) / np.hypot(r[0][1], r[1][1]); return z, 2 * stats.norm.sf(abs(z)), f'90 GHz {r[0][0]:.3f}+-{r[0][1]:.3f} deg, 150 GHz {r[1][0]:.3f}+-{r[1][1]:.3f} deg (errors treated as independent)'


def S07(h):
    'ACT TB (should be zero): size of leftovers, all bins, 90x150 GHz'
    a = act('freqs/90x150_TB'); C = np.load(f'{SP}/act/binning_20/freqs/cov_90x150_TB.npy'); k = split_ell(a[:, 0], h); d = a[k, 1]
    x = d @ np.linalg.solve(C[np.ix_(k, k)], d); return x, 2 * min(stats.chi2.sf(x, k.sum()), stats.chi2.cdf(x, k.sum())), f'chi2 for {k.sum()} bins'


def S08(h):
    'WMAP minus Planck temperature spectrum: even against odd multipoles, l=30-600'
    w = np.loadtxt(SP + '/wmap_tt.txt'); l, z = planck(); full = np.loadtxt(COS + 'TT-full_R3.01.txt'); m = (l <= 600); l = l[m]
    d = (w[l - 2, 1] - full[l - 2, 1]) / np.maximum(w[l - 2, 4], 1); k = split_ell(l, h); l, d = l[k], d[k]; s = np.where(l % 2, -1, 1)
    f = lambda y: np.mean(s * y); x = f(d); r = R0(8); n = np.array([f(d[np.argsort(l // 20 + r.random(len(l)))]) for _ in range(2000)])
    return x, two(x, n), f'{x:+.3f} of WMAP noise'


# ---------- maps ----------
NS, LM, FW = 64, 128, np.radians(1.0)
PREP = os.path.join(DATA, 'maps/prep.npz')


def prepare():
    from astropy.io import fits
    rd = lambda f, c: np.concatenate(fits.open(f'{DATA}/maps/{f}.fits', memmap=True)[1].data.field(c).reshape(-1)[None]).astype(np.float32)
    mask = hp.ud_grade(rd('mask', 0), 512, order_in='NESTED', order_out='RING', dtype=np.float32)
    out = {}; m512 = (mask > .99).astype(float); beam = hp.gauss_beam(FW, lmax=300)
    pw = hp.pixwin(512, lmax=300); sm = hp.gauss_beam(np.radians(2.), lmax=300)
    ms = hp.alm2map(hp.almxfl(hp.map2alm(m512, lmax=300, iter=1), sm), 256); out['mask'] = hp.ud_grade((ms > .95).astype(float), NS) > .75
    def go(t, bl):
        k = m512 > 0; t = np.where(k & np.isfinite(t), t, 0); t = np.where(k, t - t[k].mean(), 0)
        return hp.ud_grade(hp.alm2map(hp.almxfl(hp.map2alm(t, lmax=300, iter=1), beam / (bl * pw)), 256), NS)
    for n in ('hm1', 'hm2'):
        out[n] = go(hp.ud_grade(rd(n, 0), 512, order_in='NESTED', order_out='RING') * 1e6, hp.gauss_beam(np.radians(5 / 60), lmax=300))
    for b, das in (('V', ('V1', 'V2')), ('W', ('W1', 'W2', 'W3', 'W4'))):
        bl = np.mean([np.loadtxt(f'{DATA}/maps/bl_{d}.txt')[:301, 1] for d in das], 0)      # measured WMAP beams
        t = hp.reorder(rd('wmap_' + b, 0), n2r=True) * 1e3; N = hp.reorder(rd('wmap_' + b, 1), n2r=True)
        out[b] = go(t, bl); out['N' + b] = hp.ud_grade(N, NS, power=0)
        # noise level per nside-64 pixel after the same smoothing, from the published sigma0
        s0 = dict(V=3.137e3, W=6.549e3)[b]; r = R0(77); acc = 0
        for i in range(12): acc = acc + go(r.standard_normal(len(N)) * s0 / np.sqrt(N), bl) ** 2
        out['S' + b] = np.sqrt(hp.smoothing(acc / 12, fwhm=np.radians(6)))
    np.savez_compressed(PREP, **out)


VEC = np.array(hp.pix2vec(NS, np.arange(12 * NS * NS))); PATCH = hp.nest2ring(4, hp.ang2pix(4, *hp.pix2ang(NS, np.arange(12 * NS * NS)), nest=True)) * 0 + hp.ang2pix(4, *hp.pix2ang(NS, np.arange(12 * NS * NS)), nest=True)
ECL = hp.Rotator(coord=['G', 'E'])(VEC); THB, PHB = hp.vec2ang(ECL.T); BETA = np.pi / 2 - THB
EP = np.array(hp.Rotator(coord=['E', 'G'])(np.array([0, 0, 1.])))
SGP = np.array(hp.ang2vec(np.radians(90 - 6.32), np.radians(47.37)))    # supergalactic pole
TLM = np.arange(LM + 1); CL = np.zeros(LM + 1); CL[2:] = TH[:LM - 1, 1] * 2 * np.pi / (TLM[2:] * (TLM[2:] + 1)) * hp.gauss_beam(FW, lmax=LM)[2:] ** 2


class Sky:
    def __init__(s, h):
        p = np.load(PREP); s.p = {k: p[k] for k in p.files}
        s.k = s.p['mask'] & np.isin(PATCH, split_patches(h)); s.T = .5 * (s.p['hm1'] + s.p['hm2'])
        s.sims = None

    def fields(s, T):
        """Temperature, gradient (d/dtheta, d/dphi) and two smoother copies; map limited to l<=128."""
        a = hp.map2alm(np.where(s.p['mask'], T, 0), lmax=LM, iter=1); t, dt, dp = hp.alm2map_der1(a, NS)
        s2 = hp.gauss_beam(np.radians(4.), lmax=LM); s3 = hp.gauss_beam(np.radians(10.), lmax=LM)
        b = hp.alm2map_der1(hp.almxfl(a, s2), NS); c = hp.alm2map_der1(hp.almxfl(a, s3), NS); return t, dt, dp, b, c

    def simulate(s, n=NSIM):
        """Theory skies with the same mask, reduced to the numbers each test needs."""
        if s.sims is None:
            r = np.random.RandomState(SEED % 2 ** 31); np.random.seed(SEED % 2 ** 31)
            s.sims = [s.reduce(hp.synfast(CL, NS, lmax=LM, new=True), r) for _ in range(n)]
        return s.sims

    def reduce(s, T, r=None):
        k = s.k; t, dt, dp, b, c = s.fields(T); o = {}; g2 = dt ** 2 + dp ** 2; x = t[k] - t[k].mean(); sd = x.std()
        o['M01'] = np.mean(x * g2[k]) / (sd * g2[k].mean())                                     # hot v cold: steeper gradients?
        u = c[0][k] - c[0][k].mean(); w = (dt * b[2] - dp * b[1])[k]; o['M02'] = np.mean(u * w) / (u.std() * w.std())   # handedness
        for nm, pole in (('M03', EP), ('M04', SGP)):
            e = pole[:, None] - VEC * (pole @ VEC); th, ph = hp.vec2ang(VEC.T); et = np.array([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)]); ep = np.array([-np.sin(ph), np.cos(ph), 0 * ph])
            q = 2 * np.arctan2(np.sum(e * ep, 0), np.sum(e * et, 0)); o[nm] = np.mean(((dt ** 2 - dp ** 2) * np.cos(q) + 2 * dt * dp * np.sin(q))[k]) / g2[k].mean()
        th = np.abs(BETA[k]); o['M05'] = np.corrcoef((t - b[0])[k] ** 2, np.sin(th))[0, 1]         # small-scale power v ecliptic latitude
        o['M06'] = np.corrcoef(x, np.log(s.p['NW'][k]))[0, 1]
        z = (t - b[0])[k]; o['M07'] = stats.skew(z); o['M08'] = stats.kurtosis(z)
        return o


SKYDOC = dict(M01='Are hot spots steeper-sided than cold spots? 1-degree Planck map', M02='Handedness of the temperature map: do slopes at 1 and 4 degrees twist one way around warm regions?',
              M03='Do temperature slopes line up with the ecliptic (Solar System) north-south direction?', M04='Do temperature slopes line up with the supergalactic (local galaxy sheet) direction?',
              M05='Small-scale strength against ecliptic latitude', M06='Temperature against how often WMAP looked there', M07='Skew of 1-4 degree structure', M08='Outliers (kurtosis) in 1-4 degree structure')


def simtest(name):
    def f(s):
        if not hasattr(s, 'obs'): s.obs = s.reduce(s.T)
        x = s.obs[name]; n = np.array([q[name] for q in s.simulate()]); return x, two(x, n), f'simulated skies {n.mean():.4f}+-{n.std():.4f}, {(x-n.mean())/n.std():+.1f} sigma'
    f.__doc__ = SKYDOC[name]; return f


def _patchreg(s, d, X, key, sig=None):
    """Slope of d on X with a null from flipping signs of whole patches."""
    k = s.k & np.isfinite(d); y = d[k] - d[k].mean(); x = X[k] - X[k].mean(); w = np.ones(len(y)) if sig is None else sig[k] ** -2.
    y = y - np.sum(w * y) / w.sum(); x = x - np.sum(w * x) / w.sum(); p = PATCH[k]; v = np.bincount(p, w * x * y, 192); v = v[np.unique(p)]
    r = R0(key); b = v.sum() / np.sum(w * x * x); n = np.array([np.sum(v * r.choice([-1, 1], len(v))) for _ in range(20000)]) / np.sum(w * x * x); return b, two(b, n), n.std()


def M09(s):
    'WMAP (V band) minus Planck: does the difference scale with temperature? (relative calibration)'
    b, p, e = _patchreg(s, s.p['V'] - s.T, s.T, 9, s.p['SV']); return b, p, f'slope {b*100:+.3f}+-{e*100:.3f} per cent'


def M10(s):
    'WMAP (V) minus Planck against temperature squared (a non-linear response)'
    b, p, e = _patchreg(s, s.p['V'] - s.T, s.T ** 2, 10, s.p['SV']); return b * 1e4, p, f'{b*1e4:+.3f}+-{e*1e4:.3f} uK per (100 uK)^2'


def M11(s):
    'WMAP W minus V against ecliptic latitude (sin beta: north against south)'
    b, p, e = _patchreg(s, s.p['W'] - s.p['V'], np.sin(BETA), 11, s.p['SW']); return b, p, f'{b:+.2f}+-{e:.2f} uK pole to equator'


def M12(s):
    'Planck first half-mission minus second, against temperature'
    b, p, e = _patchreg(s, s.p['hm1'] - s.p['hm2'], s.T, 12); return b, p, f'slope {b*100:+.4f}+-{e*100:.4f} per cent'


def M13(s):
    'WMAP (V) minus Planck: bigger mismatches near the ecliptic plane than noise predicts?'
    d = (s.p['V'] - s.T) / s.p['SV']; q = (d - d[s.k].mean()) ** 2; b, p, e = _patchreg(s, q, np.abs(np.sin(BETA)), 13); return b, p, f'slope {b:+.3f}+-{e:.3f} (mean scaled square {q[s.k].mean():.2f})'


def M14(s):
    'Extreme mismatches between WMAP (V) and Planck at 1 degree: largest in noise units'
    d = (s.p['V'] - s.T) / s.p['SV']; d = d[s.k] - d[s.k].mean(); sd = d.std(); x = np.abs(d).max() / sd; n = len(d) * .8
    return x, 1 - (1 - 2 * stats.norm.sf(x)) ** n, f'largest {x:.2f} sigma among {len(d)} pixels, kurtosis {stats.kurtosis(d):+.3f}'


TESTS = {k: v for k, v in sorted(globals().items()) if k[0] in 'S' and k[1:].isdigit()}
TESTS.update({k: simtest(k) for k in SKYDOC}); TESTS.update({k: v for k, v in sorted(globals().items()) if k[0] == 'M' and k[1:].isdigit()})

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'prepare': prepare()
    elif mode in ('open', 'hidden'):
        names = sys.argv[2:] or (list(TESTS) if mode == 'open' else []); s = Sky(mode) if any(n[0] == 'M' for n in names) else None
        if s: print('sky fraction', round(s.k.mean(), 3))
        for k in names:
            x, p, note = TESTS[k](s if k[0] == 'M' else mode); print(f'{k}|{TESTS[k].__doc__}|{x:.4g}|{p:.4g}|{note}', flush=True)
