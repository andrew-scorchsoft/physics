"""P17 checks, run after the planned number. None of these changes the verdict."""
from sample17 import *
c0 = pd.read_pickle(D+'/c17.pkl'); L = []
def row(name, t, b=None, x=None):
    b = t.n_i.values if b is None else b; m, eg, es = gap(t.x.values if x is None else x, b, t.patch.values, 500); L.append([name, m, max(eg, es), len(t)]); print(f'{name:52s} {m:+.2f} +/- {max(eg, es):.2f}  n={len(t)}', flush=True)
u = c0.x.notna(); c = c0[u]
for b in 'ugriz':
    row(f'{b} band, cmodel', c, split(c0, b)[u]); row(f'{b} band, model magnitudes', c, split(c0, b, 'mo')[u])
# A rough band-shift correction: read each galaxy's magnitude at the wavelength that lands in the band at z = 0.55, by straight-line interpolation between its own five bands
lam = np.log(np.array([3551, 4686, 6166, 7480, 8932.])); Y = np.nan_to_num(np.column_stack([c0['mo_'+x] for x in 'ugriz']), nan=26., posinf=26.).clip(12, 26)
for q, b in enumerate('ugriz'):
    want = lam[q]+np.log((1+c0.Z.values)/1.55); i = np.clip(np.searchsorted(lam, want)-1, 0, 3); a = np.arange(len(c0)); c0['ks_'+b] = c0['cm_'+b]-c0['mo_'+b].clip(12, 26).fillna(26)+Y[a, i]+(Y[a, i+1]-Y[a, i])*(want-lam[i])/(lam[i+1]-lam[i])
for b in 'ugriz': row(f'{b} band, cmodel with a rough band-shift correction', c0[u], split(c0, b, 'ks')[u])
c = c0[u]; bk = pd.Series(split(c0, 'i', 'ks'), index=c0.index)[u]
for lo, hi in ((.44, .48), (.48, .52), (.52, .56), (.56, .60), (.60, .70)): k = c.Z.between(lo, hi); row(f'i with that correction, redshift {lo}-{hi}', c[k], bk[k].values)
raw = C*(c0.Z.astype(float)-c0.zd)/(1+c0.zd); t = c0[raw.abs() < 3000].copy(); t['x'] = raw[t.index]; row('i, cut at 3,000 km/s instead of 300', t); row('i, cut at 200 km/s', c[c.x.abs() < 200])
md = c.x.median(); sg = 1.4826*(c.x-md).abs().median(); row('i, clipped at 4 times the scatter', c[(c.x-md).abs() < 4*sg]); rng = np.random.default_rng(2); f = lambda v, b: np.median(v[b])-np.median(v[~b]); xx, bb = c.x.values, c.n_i.values
e = np.std([f(xx[k], bb[k]) for k in (rng.integers(0, len(xx), len(xx)) for _ in range(300))]); L.append(['i, medians', f(xx, bb), e, len(c)]); print('medians', L[-1])
for n, k in (('BOSS spectra only', c.IMATCH == 1), ('north', c.cap == 0), ('south', c.cap == 1), ('0.53 < z < 0.57, where the band shift vanishes', c.Z.between(.53, .57)), ('only DESI redshifts with DELTACHI2 > 40', c.dchi > 40)): row('i, '+n, c[k])
for lo, hi in ((.44, .48), (.48, .52), (.52, .56), (.56, .60), (.60, .70)): row(f'i, redshift {lo}-{hi}', c[c.Z.between(lo, hi)])
def weighted(w, name):
    w = np.asarray(w, float); b = c.n_i.values; x = c.x.values; g = resample(np.c_[w*x*b, w*x*~b], np.c_[w*b, w*~b], c.patch.values, 500); m = np.average(x[b], weights=w[b])-np.average(x[~b], weights=w[~b]); s = (g[:, 0]-g[:, 1]).std(ddof=1); L.append([name, m, s, len(c)]); print(f'{name:52s} {m:+.2f} +/- {s:.2f}')
weighted(c.WEIGHT_SYSTOT*(c.WEIGHT_CP+c.WEIGHT_NOZ-1), "i, the paper's weights")
zb = (c0.Z/.01+1e-6).astype(int); key = zb*2+c0.n_i; weighted((key.map(key.value_counts())/key.map(key[u].value_counts()))[u], 'i, both halves given the full sample\'s redshifts')
M = np.nan_to_num(c0.cm_i.values-5*np.log10(distance(c0.Z.values)*(1+c0.Z.values)**2), nan=99); q = pd.qcut(M, 8, labels=False); col = pd.qcut((c0.mo_g-c0.mo_i).fillna(2.5), 5, labels=False); key = pd.Series((((c0.Z-.44)/.026).astype(int)*100+q*10+col)*2+c0.n_i, index=c0.index); a, b = key.value_counts(), key[u].value_counts(); w = (key.map(a)/key.map(b))[u]
print('galaxies in cells DESI never sampled', int((~key.isin(b.index)).sum()), 'largest weight', w.max().round(1)); weighted(w.clip(upper=50), 'i, reweighted to all of CMASS by redshift, brightness, colour')
print('overall mean BOSS minus DESI', c.x.mean().round(2), 'scatter', c.x.std().round(1), ' share of CMASS bright half matched', u[c0.n_i].mean().round(3), 'faint', u[~c0.n_i].mean().round(3))
cg = (c.mo_g-c.mo_i); t = c[cg.notna()]; cg = cg[cg.notna()]; h = cg > cg.groupby((t.Z/.01).astype(int)).transform('median'); row('red half minus blue half (g-i, within DESI overlap)', t, h.values)
pd.DataFrame(L, columns='check km_s err galaxies'.split()).round(3).to_csv('../results/more17.csv', index=False)
