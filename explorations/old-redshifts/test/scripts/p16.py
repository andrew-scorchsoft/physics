"""P16, the planned number, run once. Needs dry16.py first."""
from sample16 import *
s, P = pd.read_pickle(D+'/s16.pkl'), pd.read_pickle(D+'/P16.pkl'); out = []
for col, lo, hi, emax, name in (('x7', -9, -3, 1.5, 'release 7'), ('x18', -5, -1.8, 1., 'release 18')):
    Q = P if col == 'x7' else P[(s.x7.abs().values[P.c] < 300) & (s.x7.abs().values[P.o] < 300)]
    p, y = values(s, Q, col); m = y.mean(); e = errors(y, s, p); E = max(e); n = p.c.nunique()
    v = 'NO RESULT' if n < 300 or E > emax else 'FAIL' if not lo <= m <= hi else 'PASS' if m <= -3*E else 'NOT PASSED, NOT FAILED'
    print(f'{name}: {m:+.2f} +/- {E:.2f} km/s (by cluster {e[0]:.2f}, by sky pixel {e[1]:.2f}), {n} centres, {len(p)} pairs, {-m/E:.1f} errors below zero: {v}'); out.append([name, m, e[0], e[1], n, len(p), v])
pd.DataFrame(out, columns='release km_s err_cluster err_sky centres pairs verdict'.split()).round(3).to_csv('../results/p16.csv', index=False)
