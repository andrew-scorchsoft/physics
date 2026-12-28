"""P17, the planned number, run once. Needs dry17.py first."""
from sample17 import *
c = pd.read_pickle(D+'/c17.pkl'); c = c[c.x.notna()]; m, eg, es = gap(c.x.values, c.n_i.values, c.patch.values); E = max(eg, es)
v = 'NO RESULT' if E > .5 else 'FAIL' if m > 2 or m < -4 else 'PASS (inside the range), and cleared' if abs(m) <= 1.2 else 'PASS (inside the range), but not cleared'
print(f'i band, bright minus faint: {m:+.2f} +/- {E:.2f} km/s (by galaxy {eg:.2f}, by sky pixel {es:.2f}), {len(c)} galaxies: {v}'); pd.DataFrame([['i', m, eg, es, len(c), v]], columns='band km_s err_galaxy err_sky galaxies verdict'.split()).round(3).to_csv('../results/p17.csv', index=False)
