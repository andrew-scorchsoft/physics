"""P16 checks, run after the planned number. None of these changes the verdict."""
from sample16 import *
import io, contextlib
s, P = pd.read_pickle(D+'/s16.pkl'), pd.read_pickle(D+'/P16.pkl'); L = []; good = lambda q, t=s: q[(t.x7.abs().values[q.c] < 300) & (t.x7.abs().values[q.o] < 300)]
def row(name, a, b, e, n, m): L.append([name, a, b, e, n, m]); print(f'{name:62s} {a:12s} {b:+7.2f} +/- {e:.2f}   {n} centres, {m} pairs', flush=True)
def both(name, Q, t=s, clip=300, w=None):
    for col, r in (('x7', 'release 7'), ('x18', 'release 18')):
        p, y = values(t, good(Q, t) if col == 'x18' and clip == 300 else Q, col, clip)
        if len(p) > 30: row(name, r, y.mean(), max(errors(y, t, p, 400)), p.c.nunique(), len(p))
both('as planned', P)
for q in (50, 100, 200, 1000, 3000): both(f'cut at {q} km/s', P, clip=q)
for col, r in (('x7', 'release 7'), ('x18', 'release 18')):
    p, y = values(s, good(P), col); md = np.median(y); sg = 1.4826*np.median(abs(y-md)); k = abs(y-md) < 4*sg; row('pairs clipped at 4 times the scatter', r, y[k].mean(), max(errors(y[k], s, p[k], 400)), p.c[k].nunique(), k.sum()); rng = np.random.default_rng(3); _, g = np.unique(p.cl, return_inverse=True); I = [np.flatnonzero(g == i) for i in range(g.max()+1)]
    row('median over pairs', r, md, np.std([np.median(y[np.concatenate([I[i] for i in rng.integers(0, len(I), len(I))])]) for _ in range(300)]), p.c.nunique(), len(p))
    n = p.groupby('cl').cl.transform('size').values; u, i = np.unique(p.cl, return_index=True); ym = pd.Series(y).groupby(p.cl.values).mean(); row('every cluster equal, one weight each', r, ym.mean(), ym.std()/np.sqrt(len(ym)), len(ym), len(p)); print('   scatter of a pair', y.std().round(1), ' of a cluster average', ym.std().round(1), ' clusters it is worth after weighting', round(len(p)**2/(np.bincount(g)**2.).sum()))
    for nm, v in (('centres alone, DESI minus Sloan', p.c.unique()), ('others alone, DESI minus Sloan', p.o.unique())): x = s[col].values[v]; row(nm, r, x.mean(), x.std()/np.sqrt(len(x)), len(v), len(v))
n = good(P).groupby('cl').cl.transform('size'); both('at least four others', good(P)[n >= 4])
for lo, hi in ((0, 1.1), (1.1, 2.1), (2.1, 4.4), (4.4, 6)): both(f'{lo}-{hi} Mpc from the centre', P[(P.R >= lo) & (P.R < hi)])
z = s.z7.values
for lo, hi in ((.05, .13), (.13, .17), (.17, .22), (.22, .6)): both(f'centre redshift {lo}-{hi}', P[(z[P.c] >= lo) & (z[P.c] < hi)])
d4 = s.d4.values; d4 = np.where((d4 > .8) & (d4 < 2.6), d4, np.nan)
for nm, k in (('centre D4000 over 1.9', d4[P.c] >= 1.9), ('centre D4000 under 1.9', d4[P.c] < 1.9), ('other D4000 over 1.9', d4[P.o] >= 1.9), ('other D4000 1.6-1.9', (d4[P.o] >= 1.6) & (d4[P.o] < 1.9)), ('other D4000 1.4-1.6', (d4[P.o] >= 1.4) & (d4[P.o] < 1.6)), ('other D4000 under 1.4', d4[P.o] < 1.4), ('both over 1.9', (d4[P.o] >= 1.9) & (d4[P.c] >= 1.9)), ('other younger than centre by over 0.2', d4[P.c]-d4[P.o] > .2)): both(nm, P[k])
both('release 7 redshift confidence over 0.95, both galaxies', P[(s.zConf.values[P.c] > .95) & (s.zConf.values[P.o] > .95)])
both('DESI spectra from one tile only, both galaxies', P[(s.ntile.values[P.c] == 1) & (s.ntile.values[P.o] == 1)])
for nm, kw in (('matching within 1.0 arcsec', dict(rad=1.)), ('pairs chosen with DESI redshifts', dict(zsel='zd')), ('leaving out only the small pixels P05 covered', dict(small_patches=True)), ('adding DESI dark-time redshifts', dict(dark=True)), ('both of those: the biggest sample', dict(small_patches=True, dark=True))):
    with contextlib.redirect_stdout(io.StringIO()): t, Q, _ = build(**kw)
    both(nm, Q, t)
    if 'biggest' in nm: t.to_pickle(D+'/s16big.pkl'); Q.to_pickle(D+'/P16big.pkl')
pd.DataFrame(L, columns='check release km_s err centres pairs'.split()).round(3).to_csv('../results/more16.csv', index=False)
