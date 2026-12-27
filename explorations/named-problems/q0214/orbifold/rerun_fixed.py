import sys
"""All 5d frames again after the key fix in q8.py. Totals include the untwisted n_V = 5."""
from test_frames import *
from collections import Counter
for name in sys.argv[1:] or ('5d-111','5d-111p','5d-222a'):
    s=Setup(*FR[name]); c=Counter(); m=0
    for k,i,j in s.lifts():
        r=s.spectrum(i,j); m+=1
        if not all(r['lm'].values()): c['fails level matching']+=1; continue
        h=sum(r[x][0].real for x in ('-1','i','j','k')); v=sum(r[x][1].real for x in ('-1','i','j','k'))
        c['n_V %g, n_H %g'%(round(5+v/4,2),round(h/4,2))]+=1
    print(name,m,dict(c),flush=True)
