"""Dry run: shuffled redshift differences plus a known shift. Run and read before p16.py."""
from sample16 import *
s, P, q = build(); s.to_pickle(D+'/s16.pkl'); P.to_pickle(D+'/P16.pkl'); q.to_pickle(D+'/q16.pkl'); rng = np.random.default_rng(16)
for col, shifts in (('x7', (0, 6)), ('x18', (0, 3.3))):
    Q = P if col == 'x7' else P[(s.x7.abs().values[P.c] < 300) & (s.x7.abs().values[P.o] < 300)]
    p, _ = values(s, Q, col); print(col, 'pairs', len(p), ' centres', p.c.nunique(), ' other galaxies', p.o.nunique(), ' sky pixels', len(np.unique(s.patch.values[p.c])), ' galaxies dropped for differing by over 300 km/s', int((s[col].abs() >= 300).sum()), 'of', int(s[col].notna().sum()))
    ok = np.flatnonzero(s[col].abs().values < 300); t = s.copy(); base = s[col].where(s[col].abs() < 300).values.copy()
    for sh in shifts:
        o = []; E = []
        for r in range(200):
            v = base.copy(); v[ok] = base[rng.permutation(ok)]; t[col] = v; p, y = values(t, Q, col, 1e9); o.append((y-sh).mean())
            if r < 5: E.append(errors(y-sh, s, p, 300))
        e = np.mean(E, axis=0); print(f'  shift put in {-sh:+.1f}: got back {np.mean(o):+.2f}, scatter between shuffles {np.std(o):.2f}; mean quoted errors, by cluster {e[0]:.2f}, by sky pixel {e[1]:.2f}')
