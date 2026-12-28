"""Checks after the rule was applied: second splits, published values, release 7 against 18 directly, and where the offset comes from."""
from common import *
P = pairs(); m = cuts(P); m['x'] = C*(m.z7-m.z)/(1+m.z); m['gr'] = m.dg-m.dr
E = np.quantile(m.d4000_n, [.2, .4, .6, .8]); B = [(1, 1.4), (1.4, 1.6), (1.6, 1.8), (1.8, 1.9), (1.9, 2.1)]; rows = []
def line(sec, lab, v, e, n): rows.append([sec, lab, round(float(v), 2), round(float(e), 2), int(n)]); print(f'  {lab:52s} {v:+7.2f} ± {e:.2f}   n={n}')
def bins(sec, T, col, edges, val='x', by='plate', stat=mean, n=200):
    print(sec)
    for a, b in edges:
        q = T[(T[col] >= a) & (T[col] < b)]
        if len(q) > 60: line(sec, f'{col} {a:.4g} to {b:.4g}', stat(q[val]), boot(lambda t: stat(t[val]), q, by, n), len(q))
def fifths(T, col): q = np.quantile(T[col], np.linspace(0, 1, 6)); q[-1] += 1e-6; return list(zip(q[:-1], q[1:]))
def ends(sec, T, col, vals, by, stat=mean):
    """Top fifth minus bottom fifth of col, for release 7 and release 18."""
    f = fifths(T, col); a, b = f[0], f[-1]
    def g(t): lo, hi = t[(t[col] >= a[0]) & (t[col] < a[1])], t[(t[col] >= b[0]) & (t[col] < b[1])]; h = [stat(hi[v])-stat(lo[v]) for v in vals]; return np.r_[h, h[0]/h[1]]
    v, e = g(T), boot(g, T, by, 300)
    for i, l in enumerate(('release 7', 'release 18', 'ratio')): line(sec, f'{l}, top fifth minus bottom fifth of {col}', v[i], e[i], len(T))
G = join(m, manga(), 1.5); S = join(m, desi(), 1.)
for T in (G, S): T['d7'] = C*(T.zref-T.z7)/(1+T.z); T['d18'] = C*(T.zref-T.z)/(1+T.z); T['dmpa'] = C*(T.zref-T.zmpa)/(1+T.z)
G['g7'] = C*(G.ha_z-G.z7)/(1+G.z); G['g18'] = C*(G.ha_z-G.z)/(1+G.z)
print('A. Do we get our published release 18 values back? (not only main sample, redshift 0.02 to 0.15)')
w = cuts(P, False, .02, .15)
for nm, T, by in (('MaNGA', join(w, manga(), 1.5), 'plate'), ('DESI', join(w, desi(), 1.), 'area')):
    for r, c in ((18, 'z'), (7, 'z7')): T['y'] = C*(T.zref-T[c])/(1+T[c]); bins(f'A {nm} minus release {r}', T, 'd4000_n', B, 'y', by); line(f'A {nm} minus release {r}', 'old (1.9-2.1) minus young (1.0-1.4)', load.stat(T.y.values, T.d4000_n.values), boot(lambda t: load.stat(t.y.values, t.d4000_n.values), T, by, 300), len(T))
print('B. Rule repeated with other splits and samples')
ok = lambda T: T[(T.zStatus.isin([3, 4])) & (T.zConf > .9) & (T.zWarning == 0)]
for nm, T, by in (('MaNGA', G, 'plate'), ('DESI', S, 'area')):
    ends(f'B {nm}, D4000 (fifths of this sample)', T, 'd4000_n', ['d7', 'd18'], by); ends(f'B {nm}, cleanest release 7 redshifts', ok(T), 'd4000_n', ['d7', 'd18'], by)
    c = T[(abs(T.gr) < 2)].copy(); q = np.quantile(c.z, np.linspace(0, 1, 11)); c['colour_rank'] = c.gr.groupby(np.digitize(c.z, q[1:-1])).rank(pct=True); ends(f'B {nm}, colour ranked at fixed redshift', c, 'colour_rank', ['d7', 'd18'], by)
    s = T[(T.velDisp > 70) & (T.velDisp < 400)]; ends(f'B {nm}, star speed (all with 70-400)', s, 'velDisp', ['d7', 'd18'], by); s = s[s.d4000_n > 1.8]; ends(f'B {nm}, star speed, D4000 over 1.8', s, 'velDisp', ['d7', 'd18'], by)
    ends(f'B {nm}, MPA-JHU copy in place of release 7', T[T.zmpa > 0], 'd4000_n', ['dmpa', 'd18'], by)
h = G[(G.haew < -3) & (G.ha_z > 0)]; ends('B MaNGA gas (H-alpha) in place of stars', h, 'd4000_n', ['g7', 'g18'], 'plate')
print('C. Release 7 minus release 18, whole main sample')
line('C', 'all', mean(m.x), boot(lambda t: mean(t.x), m, n=50), len(m)); line('C', 'share differing by over 200 km/s, percent', 100*(abs(m.x) > 200).mean(), 0, len(m))
bins('C by star age', m, 'd4000_n', [(a, a+.1) for a in np.arange(1, 2.2, .1)], n=50)
for lab, k in (('young', m.d4000_n < E[0]), ('middle (second fifth)', (m.d4000_n >= E[0]) & (m.d4000_n < E[1])), ('old', m.d4000_n >= E[3])):
    bins(f'C {lab} by redshift', m[k], 'z', [(.02, .05), (.05, .08), (.08, .11), (.11, .15), (.15, .2)], n=50); bins(f'C {lab} by brightness', m[k], 'pr', [(12, 15.5), (15.5, 16.5), (16.5, 17), (17, 17.4), (17.4, 17.8)], n=50); bins(f'C {lab} by signal', m[k], 'sn', fifths(m, 'sn'), n=50)
    bins(f'C {lab} by date', m[k], 'mjd', fifths(m, 'mjd'), n=50)
    for s, l in ((3, 'cross-correlation and lines agree'), (4, 'cross-correlation only'), (6, 'lines plus a weaker cross-correlation')): q = m[k & (m.zStatus == s)]; line(f'C {lab} by how release 7 chose', l, mean(q.x), boot(lambda t: mean(t.x), q, n=50), len(q))
print('D. Which model spectrum did release 7 match? (one plate in five)')
X = rd('d7/x*.csv', 0).drop_duplicates(KEY+['tempNo']); X = X.merge(m[KEY+['z', 'z7', 'd4000_n', 'x', 'zStatus']], on=KEY); X['y'] = C*(X.zxc-X.z)/(1+X.z); X = X[abs(X.y) < 400]
best = X.sort_values('zConf').drop_duplicates(KEY, keep='last'); print('  final redshift equals the best model\'s own redshift in', round(100*(abs(best.zxc-best.z7) < 2e-6).mean(), 1), 'percent of', len(best))
for t in range(23, 29):
    for a, b in ((1, 1.4), (1.4, 1.7), (1.7, 2.2)):
        q = best[(best.tempNo == t) & (best.d4000_n >= a) & (best.d4000_n < b)]
        if len(q) > 200: line('D final redshift minus release 18, by best model', f'model {t}, D4000 {a}-{b}', mean(q.x), boot(lambda t: mean(t.x), q, n=50), len(q))
W = X.pivot_table(index=KEY, columns='tempNo', values='y').join(m.set_index(KEY)[['d4000_n']]).reset_index()
for t in range(23, 28):
    q = W[np.isfinite(W[t]) & np.isfinite(W[28])].copy(); q['y'] = q[t]-q[28]; line('D same spectrum, two models', f'model {t} minus model 28', mean(q.y), boot(lambda t: mean(t.y), q, n=50), len(q))
pd.DataFrame(rows, columns='check case km_s error n'.split()).to_csv(OUT+'checks.csv', index=False)
