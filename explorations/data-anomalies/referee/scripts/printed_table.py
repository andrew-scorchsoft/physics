"""Do the distances PRINTED in the Cosmicflows-4 paper (arXiv:2209.11238, Table 3, elliptical-galaxy column) follow the plus or the minus sign?
Own code; also gives the odds by shuffling which ratio goes with which group. usage: GALDATA=.. python3 -I printed_table.py"""
import os, itertools, numpy as np, pandas as pd
D = os.environ['GALDATA']; c = 299792.458; L = [l.rstrip('\n').split('\t') for l in open(D+'/other/cf4.tsv') if l.strip() and l[0] != '#']
cf = pd.DataFrame(L[3:], columns=L[0]).apply(pd.to_numeric, errors='coerce'); h = open(D+'/howlett/SDSS_PV_public.dat').readline().strip('# \n').split()
pv = pd.read_csv(D+'/howlett/SDSS_PV_public.dat', sep=r'\s+', comment='#', names=h, header=None); m = cf.merge(pv, on='PGC')
P = {44715: 34.964, 56962: 36.065, 58265: 35.510, 36071: 37.006, 55151: 37.393, 47202: 36.391, 45753: 37.443, 51335: 37.415, 47982: 37.240, 42543: 37.436}
z = np.linspace(0, .2, 4001); f = 1/np.sqrt(.31*(1+z)**3+.69); R = np.r_[0, np.cumsum((f[1:]+f[:-1])/2*np.diff(z))]*c/75; mod = lambda q: 5*np.log10(np.interp(q, z, R)*(1+q))+25; T = []
for g, d in P.items():
    s = m[m['1PGC'] == g]; n = np.isfinite(cf.DMfp[cf['1PGC'] == g]).sum()
    if len(s) < .5*n: print(g, 'left out, mostly not Sloan'); continue
    w = s.logdist_corr_err**-2; T.append((g, len(s), d-np.average(mod(s.zcmb), weights=w), np.average(s.logdist_corr, weights=w)))
T = np.array(T); x, y = T[:, 3], T[:, 2]; b = np.polyfit(x, y, 1); print('groups', len(T), '| printed offset = %.3f %+.2f x mean source ratio' % (b[1], b[0]), '| correlation %.3f' % np.corrcoef(x, y)[0, 1])
r0 = np.corrcoef(x, y)[0, 1]; print('chance of a correlation this strong by reordering: %.2g' % np.mean([abs(np.corrcoef(x[list(p)], y)[0, 1]) >= abs(r0)-1e-12 for p in itertools.permutations(range(len(x)))] if len(x) < 9 else [abs(np.corrcoef(np.random.default_rng(i).permutation(x), y)[0, 1]) >= abs(r0) for i in range(40000)]))
