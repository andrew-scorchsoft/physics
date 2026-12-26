"""Check we read the files correctly: published NANOGrav 15-year averaged RMS values, and Planck chi-squared.
Uses open-half pulsars only. Published numbers: Agazie et al. 2023, arXiv:2306.16217, model-summary table."""
import re, sys, os
import numpy as np
from common import *
tex = open(os.path.join(DATA, 'lit/ng15/table_model_summaries.tex')).read()
pub = {}
for m in re.finditer(r'\{([BJ]\d{4}\$?[-+]\$?\d+)\}\s*&(.*?)\\\\', tex):
    c = [x.strip() for x in m.group(2).split('&')]
    pub[m.group(1).replace('$', '')] = c
print('pulsar  ntoa(pub, ours)  white-or-full rms us (pub, ours)')
bad = n = 0
for p in split_pulsars('open'):
    if p not in pub:
        print(p, 'not parsed'); continue
    c = pub[p]; a = averaged(p); f = full_table(p)
    w = a['err'] ** -2
    r = lambda x: np.sqrt(np.average((x - np.average(x, weights=w)) ** 2, weights=w))
    full, white = r(a['raw']), r(a['white'])
    pf = float(re.sub(r'[^0-9.]', '', c[7])); pw = c[8]
    pw = float(re.sub(r'[^0-9.]', '', pw)) if re.search(r'\d', pw) else pf
    ok = abs(white - pw) < 0.0015 + 0.01 * pw and int(c[0]) == len(f['mjd'])
    n += 1; bad += not ok
    print(f"{p:12s} {c[0]:>6s} {len(f['mjd']):6d}  full {pf:.3f} {full:.3f}  white {pw:.3f} {white:.3f} {'' if ok else '<<'}")
print(n, 'checked', bad, 'differ')
print('open :', *split_pulsars('open')); print('hidden:', *split_pulsars('hidden'))
