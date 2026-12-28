"""P16 check 3: my plan left out all 36 large sky pixels holding any galaxy in P05's file. P05 itself had matches in 30. What if only those go?"""
from sample16 import *
s, P = pd.read_pickle(D+'/s16.pkl'), pd.read_pickle(D+'/P16.pkl'); sv = desi('sv3b', 40); k = s.z18.between(.02, .15) & (s.zw18 == 0); i, j = mutual(unit(s.ra[k], s.dec[k]), unit(sv['TARGET_RA'], sv['TARGET_DEC']), 1.); u, n = np.unique(sv['HEALPIX'][j]//64, return_counts=True); print('large pixels with a galaxy P05 could match:', len(u), ' matches', len(i))
for a, z in dict(x7='z7', x18='z18').items(): s[a] = C*(s.zd-s[z])/(1+s[z]); s.loc[np.isin(s.patch, u), a] = np.nan
s.loc[s.zw18 != 0, 'x18'] = np.nan; g = lambda v: s.x7.abs().values[v] < 300
for col in ('x7', 'x18'): p, y = values(s, P[g(P.c) & g(P.o)], col); print(f'{col}: {y.mean():+.2f}, errors by cluster and by sky pixel', np.round(errors(y, s, p), 2), p.c.nunique(), 'centres', len(p), 'pairs')
