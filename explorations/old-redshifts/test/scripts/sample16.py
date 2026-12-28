"""Build the P16 sample: matched galaxies, clusters and pairs. Prints counts only, never a redshift difference between surveys."""
from base import *
def build(zsel='z7', rad=1.5, dark=False, verbose=True, small_patches=False):
    s, _ = sloan7(); d = desi('bright', 40)
    if dark: e = desi('dark', 40); d = np.concatenate([d, e[~np.isin(e['TARGETID'], d['TARGETID'])]])
    us, ud = unit(s.ra, s.dec), unit(d['TARGET_RA'], d['TARGET_DEC']); i, j = mutual(us, ud, rad)
    if verbose: print('release 7 galaxies', len(s), ' matched to DESI', len(i), ' matched by chance with DESI moved 1 arcmin', len(mutual(us, unit(d['TARGET_RA'], d['TARGET_DEC']+1/60), rad)[0]))
    for a, b in dict(zd='Z', zed='ZERR', pix='HEALPIX', fg='FLUX_G', fr='FLUX_R', fz='FLUX_Z', ntile='COADD_NUMTILE', nexp='COADD_NUMEXP', tid='TARGETID', mjd0='MIN_MJD', mjd1='MAX_MJD').items():
        s[a] = np.nan if a != 'tid' else np.int64(-1); s.loc[i, a] = d[b][j]
    sv = desi('sv3b', 40); div = 1 if small_patches else 64; bad = np.unique(sv['HEALPIX']//div); s['patch'] = s.pix//64; s['sv3'] = np.isin(s.pix//div, bad)
    if verbose: print('sky pixels left out as P05 patches', len(bad), '; matched galaxies in them', int(s.sv3.sum()))
    for a, z in dict(x7='z7', x18='z18').items(): s[a] = C*(s.zd-s[z])/(1+s[z])          # DESI minus Sloan over 1+z, km/s
    s.loc[s.zw18 != 0, 'x18'] = np.nan; s.loc[s.sv3, ['x7', 'x18']] = np.nan
    q = clusters(); q = q[q.zsp > 0].reset_index(drop=True); r, c = cKDTree(us).query(unit(q.ra, q.dec)); k = (r < np.radians(2/3600)) & (abs(s.z7.values[c]-q.zsp) < .01); q, c = q[k], c[k]; c, u = np.unique(c, return_index=True); q = q.iloc[u]
    if verbose: print('clusters whose centre has a release 7 redshift', len(c), ' centres with a usable DESI redshift too', int((s.x7.abs().values[c] < 300).sum()))
    use = s if zsel == 'z7' else s[s.zd.notna()]; id_ = use.index.values; T = cKDTree(us[id_]); z = s[zsel].values; P = []
    for n, a in enumerate(c):
        if not np.isfinite(z[a]): continue
        A = distance(z[a]); b = id_[np.array(T.query_ball_point(us[a], 2*np.sin(6/A/2)), int)]; sep = 2*np.arcsin(np.linalg.norm(us[b]-us[a], axis=1)/2)
        k = (abs(C*(z[b]-z[a])/(1+z[a])) < 1500) & (sep > np.radians(2/3600)); P.append(np.c_[np.full(k.sum(), n), np.full(k.sum(), a), b[k], sep[k]*A])
    P = np.vstack(P); return s, pd.DataFrame(dict(cl=P[:, 0].astype(int), c=P[:, 1].astype(int), o=P[:, 2].astype(int), R=P[:, 3])), q.reset_index(drop=True)
def values(s, P, col, clip=300):
    """Rows of P where both galaxies are good, and (other minus centre) in DESI less the same in Sloan."""
    zs = dict(x7='z7', x18='z18')[col]; x = s[col].values; z = s[zs].values; k = (abs(x[P.c]) < clip) & (abs(x[P.o]) < clip); p = P[k]
    return p, x[p.o]*(1+z[p.o])/(1+z[p.c])-x[p.c]
def errors(y, s, p, n=1000):
    """Error from drawing whole clusters, and from drawing whole nside-8 sky pixels (by the centre's position)."""
    w = np.ones(len(y)); return [resample(y, w, g, n).std(ddof=1) for g in (p.cl.values, s.patch.values[p.c])]
