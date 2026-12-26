"""Pulsar timing tests. Each function takes the half's data and returns (statistic, p, effect note).
Usage: python pulsar_tests.py open            run every test on the open half and log it
       python pulsar_tests.py hidden P04 ...  run named, locked tests on the hidden half
       python pulsar_tests.py check           planted signals and scrambled data"""
import sys, glob, json, os
import numpy as np
from scipy import stats
from common import *

NS = 2000


def rng(k): return np.random.default_rng([SEED, k])


def moon(t):
    """Geocentric unit vector to the Moon in ecliptic axes, good to about half a degree."""
    T = (t - 51544.5) / 36525
    D, M, Mp, F, L = [np.radians(a + b * T) for a, b in ((297.850, 445267.1115), (357.529, 35999.0503),
                      (134.963, 477198.8676), (93.272, 483202.0175), (218.316, 481267.8813))]
    lon = L + np.radians(6.289 * np.sin(Mp) + 1.274 * np.sin(2 * D - Mp) + 0.658 * np.sin(2 * D) + .214 * np.sin(2 * Mp)
                         - 0.186 * np.sin(M) - 0.114 * np.sin(2 * F))
    lat = np.radians(5.128 * np.sin(F) + 0.281 * np.sin(Mp + F) + 0.278 * np.sin(Mp - F))
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]).T, (D / (2 * np.pi)) % 1


def sunlon(t):
    d = t - 51544.5; g = np.radians(357.529 + .98560028 * d)
    return np.radians(280.459 + .98564736 * d + 1.915 * np.sin(g) + .02 * np.sin(2 * g))


def ecl(name):
    d = par(name); l, b = (np.radians(float((d.get(x) or d.get(y))[0])) for x, y in (('ELONG', 'LAMBDA'), ('ELAT', 'BETA')))
    return np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])


class Set:
    """All telescope visits for one half, flattened."""
    def __init__(s, names):
        s.names = names; S = [sessions(n) for n in names]
        s.psr = np.concatenate([[i] * len(x['z']) for i, x in enumerate(S)]).astype(int)
        for k in ('mjd', 'z', 'us', 'err', 'tel', 'raw'):
            setattr(s, k, np.concatenate([x[k] for x in S]))
        s.v = np.array([ecl(n) for n in names])
        s.zc = np.clip(s.z, -4, 4)              # outliers clipped for every test of averages
        s.groups = [np.where(s.psr == i)[0] for i in range(len(names))]

    def perm(s, r):
        idx = np.arange(len(s.z))
        for g in s.groups: idx[g] = r.permutation(g)
        return idx


def two(x, null):
    c = np.median(null)
    return (1 + np.sum(np.abs(null - c) >= abs(x - c))) / (1 + len(null))


def upper(x, null): return (1 + np.sum(null >= x)) / (1 + len(null))


def P01(s):
    'Late versus early outliers: (count z>3 minus count z<-3); sign flips'
    x = (s.z > 3).sum() - (s.z < -3).sum(); n = (np.abs(s.z) > 3).sum()
    return x, stats.binomtest(int((s.z > 3).sum()), int(n)).pvalue, f'{(s.z>3).sum()} late, {(s.z<-3).sum()} early of {len(s.z)}'


def P02(s):
    'Common skew of ordinary residuals: mean over pulsars of (mean-median)/scatter, each pulsar one vote'
    x = np.array([np.mean(s.zc[g]) - np.median(s.zc[g]) for g in s.groups if len(g) > 30])
    t = stats.ttest_1samp(x, 0); return t.statistic, t.pvalue, f'mean offset {x.mean():.3f} scatter units'


def P03(s):
    'Different pulsars both off by more than 3 within half a day; permuting visits within each pulsar'
    f = lambda z: _pairs_count(s, z)
    x = f(s.z); r = rng(3); null = np.array([f(s.z[s.perm(r)]) for _ in range(NS)])
    return x, upper(x, null), f'expected {null.mean():.1f}'


def _pairs_count(s, z):
    k = np.where(np.abs(z) > 3)[0]; m = s.mjd[k]; p = s.psr[k]
    a = np.abs(m[:, None] - m[None]) < .5
    return int(np.sum(np.triu(a & (p[:, None] != p[None]), 1)))


def _pairlist(s, dt, same, lo=0):
    o = np.argsort(s.mjd); I, J = [], []
    for step in range(1, 400):
        a, b = o[:-step], o[step:]; d = s.mjd[b] - s.mjd[a]
        if d.min() > dt: break
        k = (d <= dt) & (d >= lo) & (s.psr[a] != s.psr[b]) & ((s.tel[a] == s.tel[b]) == same)
        I.append(a[k]); J.append(b[k])
    return np.concatenate(I), np.concatenate(J)


def _pairsum(s, I, J, w, key):
    z = s.zc; x = np.sum(w * z[I] * z[J]) / np.sum(w ** 2) ** .5
    r = rng(key); null = []
    for _ in range(NS):
        y = z * r.choice([-1, 1], len(z)); null.append(np.sum(w * y[I] * y[J]) / np.sum(w ** 2) ** .5)
    return x, two(x, np.array(null)), f'mean correlation {np.sum(w*z[I]*z[J])/np.sum(np.abs(w)):.4f} over {len(I)} pairs'


def P04(s):
    'Same telescope, within half a day: do different pulsars arrive late together? sign flips'
    I, J = _pairlist(s, .5, True); return _pairsum(s, I, J, np.ones(len(I)), 4)


def P05(s):
    'Different telescopes, within a day: do different pulsars arrive late together? sign flips'
    I, J = _pairlist(s, 1, False); return _pairsum(s, I, J, np.ones(len(I)), 5)


def P06(s):
    'Any telescope, within a day, weighted by cosine of separation (dipole, as from a wrong Solar System centre)'
    A = [_pairlist(s, 1, x) for x in (True, False)]; I = np.r_[A[0][0], A[1][0]]; J = np.r_[A[0][1], A[1][1]]
    return _pairsum(s, I, J, np.sum(s.v[s.psr[I]] * s.v[s.psr[J]], 1), 6)


def _bins(s, y, b, n, key):
    def f(y):
        c = np.bincount(b, minlength=n); m = np.bincount(b, y, n) / np.maximum(c, 1); return np.sum(c * (m - y.mean()) ** 2) / y.var()
    x = f(y); r = rng(key); null = np.array([f(y[s.perm(r)]) for _ in range(NS)])
    c = np.bincount(b, minlength=n); m = np.bincount(b, y, n) / np.maximum(c, 1)
    return x, upper(x, null), 'bin means ' + ' '.join(f'{v:.3f}' for v in m)


def _demean(s, y):
    y = y.copy()
    for g in s.groups: y[g] -= y[g].mean()
    return y


def P07(s):
    'Average lateness by day of the week (UTC)'
    return _bins(s, _demean(s, s.zc), (np.floor(s.mjd).astype(int) + 2) % 7, 7, 7)


def P08(s):
    'Size of residuals by day of the week (UTC)'
    return _bins(s, _demean(s, np.minimum(np.abs(s.z), 4)), (np.floor(s.mjd).astype(int) + 2) % 7, 7, 8)


def _harm(s, y, ph, ks, key):
    def f(y): return sum(np.abs(np.sum(y * np.exp(2j * np.pi * k * ph))) ** 2 * 2 / np.sum(y ** 2) for k in ks)
    x = f(y); r = rng(key); null = np.array([f(y[s.perm(r)]) for _ in range(NS)])
    amp = [2 * abs(np.mean(y * np.exp(2j * np.pi * k * ph))) for k in ks]
    return x, upper(x, null), 'amplitudes ' + ' '.join(f'{a:.3f}' for a in amp)


def P09(s):
    'Lateness against phase of the Moon (once and twice a cycle)'
    return _harm(s, _demean(s, s.zc), moon(s.mjd)[1], (1, 2), 9)


def P10(s):
    'Lateness along the direction to the Moon (wrong Earth-Moon centre); microseconds, weighted'
    c = np.sum(moon(s.mjd)[0] * s.v[s.psr], 1); c = _demean(s, c); y = _demean(s, s.zc)
    sig = np.array([np.std(s.us[g]) for g in s.groups])[s.psr]; w = 1 / np.maximum(sig, .1)
    f = lambda y: np.sum(w * y * c) / np.sum((w * c) ** 2)
    x = f(y); r = rng(10); null = np.array([f(y[s.perm(r)]) for _ in range(NS)])
    return x, two(x, null), f'amplitude {x*1000:.1f} ns, null scatter {null.std()*1000:.1f} ns'


def P11(s):
    'Scatter against angle from the Sun'
    e = np.arccos(np.clip(np.cos(sunlon(s.mjd)) * s.v[s.psr, 0] + np.sin(sunlon(s.mjd)) * s.v[s.psr, 1], -1, 1))
    return _slope(s, np.abs(s.z).clip(0, 4), e, 11)


def _slope(s, y, x, key):
    y = _demean(s, stats.rankdata(y) / len(y)); x = _demean(s, stats.rankdata(x) / len(x))
    f = lambda y: np.sum(x * y) / np.sqrt(np.sum(x ** 2) * np.sum(y ** 2)); v = f(y); r = rng(key)
    null = np.array([f(y[s.perm(r)]) for _ in range(NS)]); return v, two(v, null), f'rank correlation {v:.4f}'


def P12(s):
    'Average lateness three and four times a year (once and twice are absorbed by the timing fit)'
    return _harm(s, _demean(s, s.zc), sunlon(s.mjd) / (2 * np.pi), (3, 4), 12)


def P13(s):
    'Lateness by time of day at Greenwich'
    return _harm(s, _demean(s, s.zc), s.mjd % 1, (1, 2), 13)


def P14(s):
    'Lateness against how far the pulsar is past its highest point (hour angle)'
    lon = {65: -66.75, 71: -79.84, 86: -107.62}
    ra = []
    for i in s.psr: pass
    pos = [position(par(n))[0] for n in s.names]; ra = np.degrees(np.arctan2([p[1] for p in pos], [p[0] for p in pos]))
    lst = 280.46062 + 360.98564737 * (s.mjd - 51544.5) + np.array([lon[t] for t in s.tel])
    ha = (lst - ra[s.psr] + 180) % 360 - 180
    return _slope(s, s.zc, ha, 14)


def P15(s):
    'Binary pulsars: leftover 3rd to 5th harmonics of the orbit'
    x = 0; null = np.zeros(NS); r = rng(15); n = 0; per = []
    for i, g in enumerate(s.groups):
        d = par(s.names[i])
        pb = float(d['PB'][0]) if 'PB' in d else (1 / float(d['FB0'][0]) / 86400 if 'FB0' in d else None)
        if not pb or pb > 100: continue
        E = np.exp(2j * np.pi * np.outer([3, 4, 5], s.mjd[g] / pb)); y = s.zc[g] - s.zc[g].mean(); n += 1
        f = lambda y: np.sum(np.abs(E @ y) ** 2) * 2 / np.sum(y ** 2); a = f(y); x += a
        b = np.array([f(r.permutation(y)) for _ in range(NS)]); null += b; per.append((upper(a, b), s.names[i]))
    return x, upper(x, null), f'{n} binaries, null mean {null.mean():.1f}, smallest single p {min(per)}'


def _signflip(v, key):
    v = np.asarray(v); r = rng(key); t = lambda v: v.sum() / np.sqrt((v ** 2).sum())
    null = np.array([t(v * r.choice([-1, 1], len(v))) for _ in range(20000)]); return t(v), two(t(v), null)


def _arrow(t, y, lag):
    """Third moment of changes over roughly `lag` days, scaled. Zero if the record looks alike forwards and backwards."""
    j = np.searchsorted(t, t + lag); k = j < len(t); d = y[np.minimum(j, len(t) - 1)][k] - y[k]
    return np.mean(d ** 3) / np.mean(d ** 2) ** 1.5 if k.sum() > 20 else np.nan


def P16(s):
    'Arrow of time in raw residuals: do slow drifts look different run backwards? (180-day steps)'
    v = np.array([_arrow(s.mjd[g], s.raw[g], 180) for g in s.groups]); v = v[np.isfinite(v)]
    x, p = _signflip(v, 16); return x, p, f'{(v>0).sum()} of {len(v)} pulsars positive, mean {v.mean():.3f}'


def dmx(name):
    f = glob.glob(f'{NG}/narrowband/dmx/{name}_dmxparse.nb.out')
    a = np.array([[float(x) for x in l.split()[:3]] for l in open(f[0]) if not l.startswith('#')])
    a = a[np.argsort(a[:, 0])]; return a[a[:, 2] < 5 * np.median(a[:, 2])]


def P17(s):
    'Arrow of time in the gas column (DM): sudden rises versus sudden falls (30-day steps)'
    v = []
    for n in s.names:
        a = dmx(n); v.append(_arrow(a[:, 0], a[:, 1], 30))
    v = np.array(v); v = v[np.isfinite(v)]; x, p = _signflip(v, 17)
    return x, p, f'{(v>0).sum()} of {len(v)} positive, mean {v.mean():.3f}'


def P18(s):
    'Is the gas column towards pulsars rising or falling on average?'
    v = []
    for n in s.names:
        a = dmx(n); v.append(stats.spearmanr(a[:, 0], a[:, 1])[0] if len(a) > 20 else np.nan)
    v = np.array(v); v = v[np.isfinite(v)]; x, p = _signflip(v, 18)
    return x, p, f'{(v>0).sum()} rising, {(v<0).sum()} falling, mean rank trend {v.mean():.3f}'


def P19(s):
    'Do gas columns in different directions change together? 60-day changes after removing yearly terms; time-shift null'
    grid = np.arange(55300, 58900, 60.); Y = []; V = []
    for i, n in enumerate(s.names):
        a = dmx(n); t = a[:, 0]
        if t[0] > 56500 or len(t) < 40: continue
        w = 1 / a[:, 2]; ph = 2 * np.pi * t / 365.25
        A = np.c_[np.ones(len(t)), t - 57000, np.cos(ph), np.sin(ph), np.cos(2 * ph), np.sin(2 * ph)]
        y = a[:, 1] - A @ np.linalg.lstsq(A * w[:, None], a[:, 1] * w, rcond=None)[0]
        m = np.array([np.median(y[(t >= g) & (t < g + 60)]) if ((t >= g) & (t < g + 60)).any() else np.nan for g in grid])
        d = np.diff(m); d /= 1.4826 * np.nanmedian(np.abs(d)); Y.append(np.clip(np.nan_to_num(d), -3, 3)); V.append(s.v[i])
    Y = np.array(Y)
    def f(Y): c = Y.sum(0); return np.sum(c ** 2 - (Y ** 2).sum(0)) / np.sum(Y ** 2)
    x = f(Y); r = rng(19); null = np.array([f(np.array([np.roll(y, r.integers(3, len(y) - 3)) for y in Y])) for _ in range(NS)])
    return x, two(x, null), f'{len(Y)} pulsars, null scatter {null.std():.3f}'


def fluxes(name):
    f = glob.glob(f'{NG}/narrowband/tim/{name}_PINT_*.nb.tim')[0]; m, x, n = [], [], []
    for l in open(f):
        w = l.split()
        if '-flux' in w and w[0] != 'C' and float(w[1]) > 1000:
            m.append(float(w[2])); x.append(float(w[w.index('-flux') + 1])); n.append(w[4])
    m = np.array(m); x = np.array(x); s = sessions(name); out = np.full(len(s['mjd']), np.nan); o = np.argsort(m); m, x = m[o], x[o]
    for i, t in enumerate(s['mjd']):
        a, b = np.searchsorted(m, [t - .12, t + .12]); out[i] = np.median(x[a:b]) if b > a else np.nan
    return out


def P20(s):
    'Do pulses arrive late when the pulsar looks bright? Common sign over pulsars'
    v = []
    for n, g in zip(s.names, s.groups):
        f = fluxes(n); k = np.isfinite(f); v.append(stats.spearmanr(f[k], s.z[g][k])[0] * np.sqrt(k.sum()) if k.sum() > 25 else np.nan)
    v = np.array(v); v = v[np.isfinite(v)]; x, p = _signflip(v, 20)
    q = stats.chi2.sf(np.sum(v ** 2), len(v)); return x, p, f'{(v>0).sum()} of {len(v)} positive; any-sign chi2 p={q:.3g}'


def P21(s):
    'Arrow of time in brightness: does it jump up and fade, or the reverse? (30-day steps, log flux)'
    v = []
    for n, g in zip(s.names, s.groups):
        f = fluxes(n); k = np.isfinite(f) & (f > 0); v.append(_arrow(s.mjd[g][k], np.log(f[k]), 25) if k.sum() > 40 else np.nan)
    v = np.array(v); v = v[np.isfinite(v)]; x, p = _signflip(v, 21)
    return x, p, f'{(v>0).sum()} of {len(v)} positive, mean {v.mean():.3f}'


def P22(s):
    'Lateness against how long since the pulsar was last observed'
    g0 = np.zeros(len(s.z))
    for g in s.groups: g0[g] = np.r_[0, np.diff(s.mjd[g])]
    return _slope(s, s.zc, g0, 22)


def P23(s):
    'Lateness against the rate of change of the length of day (Earth rotation)'
    m, u = [], []
    for l in open(glob.glob(NG + '/clock/ut1.dat')[0]):
        w = l.split()
        if len(w) >= 2 and w[0].isdigit() and 40000 < int(w[0]) < 60000:
            for k, x in enumerate(w[1:7]):
                if x.isdigit(): m.append(int(w[0]) + 5 * k); u.append(int(x) * 1e-4)
    m = np.array(m, float); u = np.array(u); o = np.argsort(m); m, u = m[o], u[o]
    lod = np.interp(s.mjd, .5 * (m[1:] + m[:-1]), np.diff(u) / np.diff(m)); return _slope(s, s.zc, lod, 23)


def P24(s):
    'Shared wiggles across radio channels: average residual against frequency, pulsars at the same telescope'
    out = 0; nul = np.zeros(NS); r = rng(24); note = []
    for tel, lo, hi in (('G', 1150, 1880), ('A', 1150, 1750), ('G', 725, 920)):
        b = np.arange(lo, hi + 1, 25 if hi > 1000 else 12.5); M = []
        for n in s.names:
            f = full_table(n); k = (f['tel'] == tel) & (f['freq'] > lo) & (f['freq'] < hi) & (np.abs(f['white'] / f['err']) < 5)
            if k.sum() < 1000: continue
            i = np.digitize(f['freq'][k], b) - 1; w = f['err'][k] ** -2; W = np.bincount(i, w, len(b) - 1)
            m = np.bincount(i, w * f['white'][k], len(b) - 1) / np.maximum(W, 1e-30); q = m * np.sqrt(W); q[W == 0] = 0
            M.append(np.clip(q, -5, 5))
        M = np.array(M)
        st = lambda e: np.sum((e @ M) ** 2) / len(M)
        x = st(np.ones(len(M))); y = np.array([st(r.choice([-1, 1], len(M))) for _ in range(NS)])
        out += x / y.mean(); nul += y / y.mean(); note.append(f'{tel}{lo}: {x/y.mean():.2f} ({len(M)} psr)')
    return out, upper(out, nul), 'power over chance ' + ', '.join(note)


def epta(name):
    alias = {'B1855+09': 'J1857+0943'}; q = alias.get(name, name)
    f = os.path.join(DATA, f'epta/x/EPTA-DR2/EPTA-DR2/DR2full/{q}/{q}.par')
    return {l.split()[0]: l.split()[1:] for l in open(f) if l.split()} if os.path.exists(f) else None


def _compare(s):
    rows = []
    for n in s.names:
        e = epta(n)
        if not e: continue
        d = par(n); c = max(1, float(e['CHI2R'][0])) ** .5
        v, lam, bet = position(d); z = np.array([0, 0, 1.]); a = np.cross(z, v); a /= np.linalg.norm(a); dd = np.cross(v, a)
        # ecliptic proper motion to equatorial: rotate by the angle between the two norths
        eps = np.radians(84381.406 / 3600); ez = np.array([0, -np.sin(eps), np.cos(eps)]); el = np.cross(ez, v); el /= np.linalg.norm(el); eb = np.cross(v, el)
        pl, pb = fitted(d, 'PMELONG') or fitted(d, 'PMLAMBDA'), fitted(d, 'PMELAT') or fitted(d, 'PMBETA')
        m = pl[0] * el + pb[0] * eb
        for lab, vec, k in (('PMRA', a, 'PMRA'), ('PMDEC', dd, 'PMDEC')):
            if k in e: rows.append((n, lab, m @ vec, np.hypot(pl[1] * (el @ vec), pb[1] * (eb @ vec)), float(e[k][0]), float(e[k][2]) * c, bet))
        px = fitted(d, 'PX')
        if px and 'PX' in e and len(e['PX']) > 2: rows.append((n, 'PX', *px, float(e['PX'][0]), float(e['PX'][2]) * c, bet))
    return rows


def P25(s):
    'NANOGrav and European results for the same pulsars: distance and sky motion, do they agree within errors?'
    R = _compare(s); q = np.array([(r[2] - r[4]) / np.hypot(r[3], r[5]) for r in R]); x = np.sum(q ** 2); w = np.argsort(-np.abs(q))[:4]
    return x, stats.chi2.sf(x, len(q)), f'{len(q)} numbers; largest: ' + ', '.join(f'{R[i][0]} {R[i][1]} {q[i]:+.1f}' for i in w)


def P26(s):
    'NANOGrav minus European parallax: common sign?'
    q = np.array([(r[2] - r[4]) / np.hypot(r[3], r[5]) for r in _compare(s) if r[1] == 'PX']); t = stats.ttest_1samp(q, 0)
    return t.statistic, t.pvalue, 'pulls ' + ' '.join(f'{x:+.1f}' for x in q)


def _published(s):
    """Same comparison with the European paper's published values, whose errors allow for noise."""
    from epta_published import EQ, EL
    rows = []
    for n in s.names:
        e = EQ.get(n) or EL.get(n)
        if not e: continue
        d = par(n); v, lam, bet = position(d); eps = np.radians(84381.406 / 3600)
        a = np.cross([0, 0, 1.], v); a /= np.linalg.norm(a); dd = np.cross(v, a)
        el = np.cross([0, -np.sin(eps), np.cos(eps)], v); el /= np.linalg.norm(el); eb = np.cross(v, el)
        pl, pb = fitted(d, 'PMELONG') or fitted(d, 'PMLAMBDA'), fitted(d, 'PMELAT') or fitted(d, 'PMBETA')
        if n in EL: rows += [(n, 'PMLAM', *pl, *e[0:2], bet), (n, 'PMBET', *pb, *e[2:4], bet)]
        else:
            m = pl[0] * el + pb[0] * eb
            for lab, vec, k in (('PMRA', a, 0), ('PMDEC', dd, 2)):
                rows.append((n, lab, m @ vec, np.hypot(pl[1] * (el @ vec), pb[1] * (eb @ vec)), e[k], e[k + 1], bet))
        px = fitted(d, 'PX')
        if px and e[4]: rows.append((n, 'PX', *px, e[4], e[5], bet))
    return rows


def P27(s):
    'NANOGrav versus the European paper\'s published values (their noise-aware errors): distance and sky motion'
    R = _published(s); q = np.array([(r[2] - r[4]) / np.hypot(r[3], r[5]) for r in R]); x = np.sum(q ** 2); w = np.argsort(-np.abs(q))[:4]
    return x, stats.chi2.sf(x, len(q)), f'{len(q)} numbers; largest: ' + ', '.join(f'{R[i][0]} {R[i][1]} {q[i]:+.1f}' for i in w)


TESTS = {k: v for k, v in globals().items() if k[0] == 'P' and k[1:].isdigit()}

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode in ('open', 'hidden'):
        s = Set(split_pulsars(mode)); print(len(s.names), 'pulsars', len(s.z), 'visits')
        for k in (sys.argv[2:] or (TESTS if mode == 'open' else [])):
            x, p, note = TESTS[k](s); print(f'{k}|{TESTS[k].__doc__}|{x:.4g}|{p:.4g}|{note}', flush=True)
