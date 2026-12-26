"""usage: run.py check | real.  'check' never prints the real slope. 'real' refuses to run twice."""
import sys, os, csv, numpy as np
from flow import *
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
def shuffled(z, rng):
    """Order that swaps galaxies only with others of similar redshift (bins of 500 km/s)."""
    b = np.floor(z*C/500); p = np.arange(len(z)); a = np.argsort(b, kind='stable'); p[a] = np.lexsort((rng.random(len(z)), b)); return p
def check():
    rng = np.random.default_rng(42); T = []
    # 1. Does the arithmetic have the right sign? Put galaxies at known distances, give them known speeds, rebuild y.
    zb = rng.uniform(.015, .06, 5000); v = rng.normal(0, 200, 5000); z = (1+zb)*(1+v/C)-1; y = (modulus(z)-(5*np.log10(dist(zb)*(1+z))+25))/5; x = predicted(z*C, v)
    T.append(['sign of the arithmetic', '', 'made-up galaxies', f'{np.polyfit(x, y, 1)[0]:+.4f}', '', 'should be +1; moving away means nearer than redshift suggests'])
    g = grid('2MPP_redshift'); q = np.arange(129)*312.5-20000; X = np.stack(np.meshgrid(q, q, q, indexing='ij'), -1); r = np.linalg.norm(X, axis=-1); a = np.isfinite(g[..., 0]) & (r > 0)
    pr = (np.asarray(g[..., 1:])*X).sum(-1)[a]/r[a]; T.append(['map column is outward speed', '2M++', int(a.sum()), f'{abs(pr-g[..., 0][a]).max():.2g} km/s', '', 'largest gap between the column and (velocity . direction)'])
    s = grid('2MPP_SDSS'); k = a & np.isfinite(s[..., 0]) & (r < 18000); A, B = np.asarray(g[..., 1:])[k], np.asarray(s[..., 1:])[k]
    # orthogonal slope between the two versions of the map
    for i, n in enumerate('xyz'): cv = np.cov(A[:, i], B[:, i]); t = np.linalg.eigh(cv)[1][:, 1]; T.append([f'growth strength built in ({n})', '2M++', int(k.sum()), f'{t[0]/t[1]:.3f}', '', 'ratio to the 2MPP_SDSS version (Said fit 0.314); 0.43 would give 1.37'])
    c, S = samples(); T.append(['galaxies in both samples', '', int((S['Sloan'] & S['6dF']).sum()), '', '', 'the definitions overlap'])
    for n, k in S.items():
        x, y, e, z, ce, _ = ready(c, k, g); T.append([f'{n}: sizes', '2M++', len(x), f'{len(np.unique(ce))} cells', '', f'x scatter {x.std():.5f}, y scatter {y.std():.4f}, median error {np.median(e):.3f}, {k.sum()-len(x)} dropped'])
        b0 = []; er = []
        for i in range(300): b, s_, _ = slope(y, e, design(x[shuffled(z, rng)], z), ce, 200, i); b0.append(b); er.append(s_)
        b0, er = np.array(b0), np.array(er); T.append([f'{n}: scrambled', '2M++', len(x), f'{b0.mean():+.3f}', f'{b0.std():.3f}', f'mean and spread of 300; typical quoted error {er.mean():.3f}; beyond 3 errors {np.mean(abs(b0/er) > 3):.3f}'])
        for sl in ([.73, -.73] if n == 'Sloan' else [.86, -.86]):
            b1 = [];
            for i in range(300): p = shuffled(z, rng); b1.append(slope(y[p]+sl*x, e[p], design(x, z), ce, 200, i)[:2])
            b1 = np.array(b1); w = np.mean((b1[:, 0] > -1.1) & (b1[:, 0] < -.36) & (b1[:, 0] < -3*b1[:, 1])) if n == 'Sloan' else np.mean(b1[:, 0] > 2*b1[:, 1])
            T.append([f'{n}: planted {sl:+.2f}', '2M++', len(x), f'{b1[:, 0].mean():+.3f}', f'{b1[:, 0].std():.3f}', f'meets the rule for {"a pass" if n == "Sloan" else "a working control"} {w:.0%} of the time'])
    save('check.csv', ['check', 'map', 'number', 'result', 'spread', 'note'], T)
def save(f, h, T):
    with open(f'{OUT}/{f}', 'w', newline='') as o: w = csv.writer(o); w.writerow(h); w.writerows(T)
    for t in T: print(*t, sep=' | ')
def real():
    assert not os.path.exists(f'{OUT}/real.csv'), 'already run'
    c, S = samples(); T = []
    for m in ('2MPP_redshift', '2MRS_redshift'):
        for n, k in S.items(): x, y, e, z, ce, _ = ready(c, k, grid(m)); b, s, B = slope(y, e, design(x, z), ce); T.append([m, n, len(x), len(np.unique(ce)), f'{b:+.4f}', f'{s:.4f}', f'{b/s:+.2f}', *(f'{q:+.3f}' for q in np.percentile(B, [2.5, 97.5]))])
    save('real.csv', ['map', 'sample', 'galaxies', 'sky_cells', 'slope', 'error', 'slope_over_error', 'low95', 'high95'], T)
if __name__ == '__main__': {'check': check, 'real': real}[sys.argv[1]]()
