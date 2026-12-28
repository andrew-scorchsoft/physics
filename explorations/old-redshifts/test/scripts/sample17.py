"""Build the P17 sample. Prints counts only."""
from base import *
def split(c, band='i', kind='cm', step=.01, dz=0.):
    """True for galaxies brighter than the median absolute magnitude of their redshift step, from the whole sample. A missing magnitude counts as faint."""
    M = np.nan_to_num(c[f'{kind}_{band}'].values, nan=99, posinf=99, neginf=99)-5*np.log10(distance(c.Z.values)*(1+c.Z.values)**2); b = np.floor((c.Z.values-dz)/step+1e-6).astype(int); return M < pd.Series(M).groupby(b).transform('median').values
def build(rad=1.5, dchi=15):
    c = cmass(); c = c[(c.Z > .44) & (c.Z < .70)].reset_index(drop=True); print('CMASS galaxies, 0.44 < z < 0.70:', len(c), '(paper: 765,433)'); d = desi('dark', dchi); i, j = mutual(unit(c.RA, c.DEC), unit(d['TARGET_RA'], d['TARGET_DEC']), rad)
    print('matched to DESI', len(i), ' matched by chance with DESI moved 1 arcmin', len(mutual(unit(c.RA, c.DEC), unit(d['TARGET_RA'], d['TARGET_DEC']+1/60), rad)[0]))
    for a, b in dict(zd='Z', pix='HEALPIX', ntile='COADD_NUMTILE', dchi='DELTACHI2', tid='TARGETID').items(): c[a] = np.nan; c.loc[i, a] = d[b][j]
    c['patch'] = c.pix//64; c['x'] = C*(c.Z.astype(float)-c.zd)/(1+c.zd); big = abs(c.Z-c.zd) > .001*(1+c.zd); print('dropped for differing by over 0.001(1+z):', int(big.sum())); c.loc[big, 'x'] = np.nan; c['n_i'] = split(c)
    k = c.x.notna(); print('used', int(k.sum()), ' bright', int((k & c.n_i).sum()), ' faint', int((k & ~c.n_i).sum()), ' sky pixels', c.patch[k].nunique()); return c
def gap(x, b, patch, n=1000):
    """Bright half minus faint half, with errors by galaxy and by sky pixel."""
    b = np.asarray(b, bool); num, den = np.c_[x*b, x*~b], np.c_[b, ~b]; f = lambda r: (r[:, 0]-r[:, 1]).std(ddof=1); m = x[b].mean()-x[~b].mean()
    rng = np.random.default_rng(1); g = [x[b][rng.integers(0, b.sum(), b.sum())].mean()-x[~b][rng.integers(0, (~b).sum(), (~b).sum())].mean() for _ in range(n)]; return m, np.std(g, ddof=1), f(resample(num, den, patch, n))
