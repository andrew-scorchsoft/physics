"""The stated statistic on the real data, then the two secondary checks. Run once, after check.py."""
import numpy as np, load as L
m, _ = L.matched(); q, sv, p = m['d4000_n'], m['velDisp'], m['patch']; y = L.gap(m['Z'], m['z'])
r = L.stat(y, q); e = L.boot(lambda i: L.stat(y[i], q[i]), p)
print(f'MAIN old minus young: {r:+.2f} +- {e:.2f} km/s ({r/e:.1f} errors above zero)')
rows = ['check,low,high,mean_kms,error_kms,scatter_kms,n', f'main,1.9-2.1,1.0-1.4,{r:.2f},{e:.2f},,']
def line(name, a, b, k):
    c = L.cut(y[k]); e = L.boot(lambda i: L.cut(y[i][k[i]]).mean(), p)
    print(f'{name} {a}-{b}: {c.mean():+.2f} +- {e:.2f}, scatter {c.std():.1f}, n={len(c)}'); rows.append(f'{name},{a},{b},{c.mean():.2f},{e:.2f},{c.std():.1f},{len(c)}')
for b in L.BINS: line('D4000', *b, L.inbin(q, b))
for b in [(70, 150), (150, 200), (200, 250), (250, 400)]: line('star speed (D4000 over 1.8)', *b, (q > 1.8) & L.inbin(sv, b))
open('../results/main.csv', 'w').write('\n'.join(rows)+'\n')
