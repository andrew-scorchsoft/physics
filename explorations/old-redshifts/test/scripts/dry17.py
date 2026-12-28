"""Dry run for P17: shuffled differences plus a known shift. Run and read before p17.py."""
from sample17 import *
c = build(); c.to_pickle(D+'/c17.pkl'); c = c[c.x.notna()]; x, b, pt = c.x.values, c.n_i.values, c.patch.values; rng = np.random.default_rng(17)
for sh in (0, -1, 3.3):
    o = []; E = []
    for r in range(200):
        v = x[rng.permutation(len(x))]+sh*b; o.append(v[b].mean()-v[~b].mean())
        if r < 3: E.append(gap(v, b, pt, 300)[1:])
    e = np.mean(E, axis=0); print(f'  shift put in {sh:+.1f}: got back {np.mean(o):+.2f}, scatter between shuffles {np.std(o):.2f}; mean quoted errors, by galaxy {e[0]:.2f}, by sky pixel {e[1]:.2f}')
