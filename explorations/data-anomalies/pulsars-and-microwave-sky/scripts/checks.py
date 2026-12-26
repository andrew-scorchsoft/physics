"""Does the method find planted signals and stay quiet on scrambled data? Open half only."""
import copy, sys
import numpy as np
import pulsar_tests as P, sky_tests as S
from common import *

P.NS = 199; r = np.random.default_rng([SEED, 555]); base = P.Set(split_pulsars('open')); N = 100
fast = 'P01 P02 P03 P04 P05 P06 P07 P08 P09 P10 P11 P12 P13 P14 P22 P23'.split()


def rebuild(s, us):
    """Put new microsecond values back through the same scaling."""
    t = copy.copy(s); t.us = us; z = us / s.err; t.z = z.copy()
    for g in s.groups:
        for q in np.unique(s.tel[g]):
            k = g[s.tel[g] == q]; m = 1.4826 * np.median(np.abs(z[k] - np.median(z[k]))); t.z[k] = z[k] / (m if m > 0 and len(k) > 5 else z[k].std() + 1e-9)
    t.zc = np.clip(t.z, -4, 4); return t


def scramble(s):
    us, err, z = s.us.copy(), s.err.copy(), s.z.copy(); i = np.arange(len(z))
    for g in s.groups:
        for q in np.unique(s.tel[g]): k = g[s.tel[g] == q]; i[k] = r.permutation(k)
    t = copy.copy(s); t.us, t.err, t.z = us[i] * r.choice([-1, 1], len(i)), err[i], None; return rebuild(t, t.us)


hits = {k: 0 for k in fast}
for _ in range(N):
    q = scramble(base)
    for k in fast: hits[k] += P.TESTS[k](q)[1] < .05
print('SCRAMBLED: false alarms at p<0.05 in', N, 'tries:', hits, 'overall', round(sum(hits.values()) / N / len(fast), 3))

day = np.floor(base.mjd * 2).astype(int); u, di = np.unique(day, return_inverse=True)
def plant(name, make, sizes):
    for a in sizes:
        n = 40; h = sum(P.TESTS[name](rebuild(t, t.us + make(t, a)))[1] < .05 for t in (scramble(base) for _ in range(n))); print(f'PLANTED {name}: size {a} found {h}/{n}', flush=True)
plant('P04', lambda s, a: a * r.standard_normal(len(u))[di], (.05, .1, .2))                                    # shared clock jitter, us
plant('P06', lambda s, a: a * np.sum(r.standard_normal((len(u), 3))[di] * s.v[s.psr], 1), (.05, .1, .2))        # shared 3-D shake, us
plant('P10', lambda s, a: a * np.sum(P.moon(s.mjd)[0] * s.v[s.psr], 1), (.01, .02, .04))
plant('P12', lambda s, a: a * np.cos(3 * P.sunlon(s.mjd)), (.02, .04, .08))
plant('P07', lambda s, a: a * ((np.floor(s.mjd).astype(int) + 2) % 7 == 0), (.05, .1, .2))

# NANOGrav v Europe: replace NANOGrav values by the European ones plus honest noise, then add a hidden extra error
R = P._published(base); ea = np.array([x[3] for x in R]); eb = np.array([x[5] for x in R]); e = np.hypot(ea, eb)
for f in (0, 1, 1.5, 2):
    q = r.standard_normal((4000, len(e))) * np.sqrt(1 + f ** 2); print(f'P27 extra error {f} x quoted: p<0.05 in {np.mean(P.stats.chi2.sf(np.sum(q**2,1),len(e))<.05):.3f}')

s = S.Sky('open'); sims = s.simulate(300)
for k in S.SKYDOC:
    n = np.array([q[k] for q in sims]); p = np.array([S.two(n[i], np.delete(n, i)) for i in range(300)]); print(k, 'false alarms', np.mean(p < .05))
# planted sky signals: stretch along the ecliptic axis; brighten with T; twist
np.random.seed(7); th, ph = S.hp.vec2ang(S.VEC.T)
for amp in (.05, .1):
    hit = 0
    for i in range(20):
        a = S.hp.synfast(S.CL, S.NS, lmax=S.LM, new=True); A = S.hp.map2alm(a, lmax=S.LM); v = S.VEC - amp * S.EP[:, None] * (S.EP @ S.VEC); v /= np.linalg.norm(v, axis=0)
        t = S.hp.get_interp_val(a, *S.hp.vec2ang(v.T)); n = np.array([q['M03'] for q in sims]); hit += S.two(s.reduce(t)['M03'], n) < .05
    print(f'PLANTED M03: sky stretched {amp:.0%} along ecliptic axis found {hit}/20', flush=True)
for amp in (.005, .01, .02):
    hit = 0
    for i in range(40):
        t = copy.copy(s); sg = np.random.default_rng(i).choice([-1, 1], 192)[S.PATCH]; d = (s.p['V'] - s.T) ; b = S._patchreg(s, d, s.T, 1, s.p['SV'])[0]
        t.p = dict(s.p); t.p['V'] = s.T + sg * (d - b * s.T) + amp * s.T; hit += S.M09(t)[1] < .05
    print(f'PLANTED M09: calibration {amp:.1%} found {hit}/40', flush=True)
# ACT EB: draws from the published covariances
for db in (0, .2, .3, .4):
    hit = 0; n = 4000; w = []
    for q in ('90x90', '150x150'):
        a = S.act(f'freqs/{q}_EB'); C = np.load(f'{S.SP}/act/binning_20/freqs/cov_{q}_EB.npy'); k = split_ell(a[:, 0], 'open') & (a[:, 0] < 2500)
        t = np.array([S.TH[int(c) - 2, 3] - S.TH[int(c) - 2, 4] for c in a[k, 0]]); Ci = np.linalg.inv(C[np.ix_(k, k)]); w.append(np.degrees((t @ Ci @ t) ** -.5) / 2)
    x = (r.standard_normal(n) * w[0] - r.standard_normal(n) * w[1] - db) / np.hypot(*w); print(f'S06 true difference {db} deg: found {np.mean(abs(x) > 1.96):.2f}')
