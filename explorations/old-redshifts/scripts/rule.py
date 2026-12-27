"""The frozen rule, applied once as written: change in (neutral redshift minus Sloan) from the youngest to the oldest fifth by D4000."""
from common import *
m = cuts(pairs()); E = np.quantile(m.d4000_n, [.2, .4, .6, .8]); print(len(m), 'main-sample galaxies on', m.plate.nunique(), 'plates; D4000 fifths split at', E.round(3))
def f5(T): return np.digitize(T.d4000_n, E)
rows = []
def report(nm, T, by, stat, sn):
    T = T.copy(); T['d7'] = C*(T.zref-T.z7)/(1+T.z); T['d18'] = C*(T.zref-T.z)/(1+T.z)
    def g(T):
        q = f5(T); a = np.array([[stat(T[c].values[q == i]) for i in range(5)] for c in ('d7', 'd18')]); h = a[:, 4]-a[:, 0]; return np.r_[a.ravel(), h, h[0]/h[1], h[1]-h[0]]
    v, e = g(T), boot(g, T, by); n = np.bincount(f5(T), minlength=5)
    print(f'\n{nm} ({sn}), n={len(T)}, per fifth {n}')
    for j, r in enumerate(('release 7', 'release 18')): print(f'  {r:10s}', ' '.join(f'{v[5*j+i]:+6.1f}±{e[5*j+i]:.1f}' for i in range(5)), f'  oldest minus youngest {v[10+j]:+.1f} ± {e[10+j]:.1f}')
    print(f'  release 7 change / release 18 change = {v[12]:.2f} ± {e[12]:.2f}')
    for j, r in enumerate((7, 18)):
        for i in range(5): rows.append([nm, sn, f'release {r}', f'fifth {i+1}', n[i], round(v[5*j+i], 2), round(e[5*j+i], 2)])
        rows.append([nm, sn, f'release {r}', 'oldest minus youngest', len(T), round(v[10+j], 2), round(e[10+j], 2)])
    rows.append([nm, sn, 'ratio 7/18', '', len(T), round(v[12], 3), round(e[12], 3)])
G = join(m, manga(), 1.5); S = join(m, desi(), 1.)
for stat, sn in ((mean, 'clipped mean'), (median, 'median')):
    report('MaNGA', G, 'plate', stat, sn); report('DESI', S, 'area', stat, sn)
pd.DataFrame(rows, columns='reference statistic release group n km_s error'.split()).to_csv(OUT+'rule.csv', index=False)
