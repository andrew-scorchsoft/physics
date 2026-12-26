"""Referee's own check that older Sloan redshifts read low for galaxies with old stars, against MaNGA and against DESI.
No shared code with either team. Uses medians, so no clipping choices matter. usage: GALDATA=.. OLDDATA=.. python3 -I old_redshifts.py"""
import os, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
G, O = os.environ['GALDATA'], os.environ['OLDDATA']; c = 299792.458; rng = np.random.default_rng(5)
s = pd.concat([pd.read_csv(f, comment='#') for f in sorted(glob.glob(O+'/sloan/s*.csv'))], ignore_index=True)
s = s.drop_duplicates(['plate', 'mjd', 'fiberid']); print('old Sloan rows', len(s), 'versions', s.run2d.unique()[:6])
def xyz(a, d): a, d = np.radians(np.asarray(a, float)), np.radians(np.asarray(d, float)); return np.c_[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]
tree = cKDTree(xyz(s.ra, s.dec))
def fits_rows(path, want):
    """Minimal reader for one binary table."""
    f = open(path, 'rb'); off = 0; hdr = []
    for ext in range(2):
        cards = []
        while True:
            b = f.read(2880).decode('ascii'); off += 2880; cards += [b[i:i+80] for i in range(0, 2880, 80)]
            if any(q.startswith('END     ') for q in cards[-36:]): break
        hdr.append({q[:8].strip(): q[10:].split(' /')[0].strip().strip("'").strip() for q in cards if q[8:10] == '= '})
    h = hdr[1]; code = dict(K='>i8', J='>i4', I='>i2', E='>f4', D='>f8', L='S1', B='u1'); t = []
    for i in range(1, int(h['TFIELDS'])+1):
        q = h[f'TFORM{i}']; n = int(q[:-1] or 1); t.append((h[f'TTYPE{i}'], f'S{n}') if q[-1] == 'A' else (h[f'TTYPE{i}'], code[q[-1]], (n,)) if n > 1 else (h[f'TTYPE{i}'], code[q[-1]]))
    m = np.memmap(path, np.dtype(t), 'r', off, (int(h['NAXIS2']),)); return {k: np.array(m[k]) for k in want}
d = fits_rows(O+'/desi/sv3b.fits', ['TARGET_RA', 'TARGET_DEC', 'Z', 'ZWARN', 'SPECTYPE', 'DELTACHI2', 'ZCAT_PRIMARY', 'HEALPIX'])
k = (d['ZWARN'] == 0) & (np.char.strip(d['SPECTYPE']) == b'GALAXY') & (d['DELTACHI2'] > 40) & (d['ZCAT_PRIMARY'] == b'T') & (d['Z'] < .2); d = {q: v[k] for q, v in d.items()}
r, i = tree.query(xyz(d['TARGET_RA'], d['TARGET_DEC'])); j = r < np.radians(1/3600)
A = pd.DataFrame(dict(dv=c*(d['Z'][j]-s.z.values[i[j]])/(1+s.z.values[i[j]]), D4=s.d4000_n.values[i[j]], sig=s.velDisp.values[i[j]], area=d['HEALPIX'][j]//64)); A = A[abs(A.dv) < 300]
m = pd.read_csv(G+'/sdss/manga.csv', comment='#'); m = m[(m.dapqual < 2**30) & (m.drp3qual < 2**30) & (m.stellar_z > 0) & (m.snr_med_r > 5)].drop_duplicates('mangaid')
r, i = tree.query(xyz(m.objra, m.objdec)); j = r < np.radians(1.5/3600)
B = pd.DataFrame(dict(dv=c*(m.stellar_z.values[j]-s.z.values[i[j]])/(1+s.z.values[i[j]]), D4=s.d4000_n.values[i[j]], sig=s.velDisp.values[i[j]], area=m.plate.values[j])); B = B[abs(B.dv) < 300]
def gap(T): return T.dv[(T.D4 >= 1.9) & (T.D4 < 2.1)].median()-T.dv[(T.D4 >= 1.) & (T.D4 < 1.4)].median()
for nm, T in (('DESI', A), ('MaNGA', B)):
    gr = {a: x for a, x in T.groupby('area')}; ks = list(gr); bs = [gap(pd.concat([gr[ks[q]] for q in rng.integers(0, len(ks), len(ks))])) for _ in range(200)]
    print(f'{nm} minus old Sloan, old minus young galaxies (medians): {gap(T):+.1f} +- {np.std(bs):.1f} km/s, n={len(T)}')
    for a, b in ((1, 1.4), (1.4, 1.6), (1.6, 1.8), (1.8, 1.9), (1.9, 2.1)): v = T.dv[(T.D4 >= a) & (T.D4 < b)]; print(f'   D4000 {a}-{b}: median {v.median():+.1f} +- {1.253*1.4826*np.median(abs(v-v.median()))/len(v)**.5:.1f}  n={len(v)}')
    for a, b in ((70, 150), (150, 200), (200, 250), (250, 400)): v = T.dv[(T.D4 > 1.8) & (T.sig >= a) & (T.sig < b)]; print(f'   old galaxies, star speed {a}-{b}: median {v.median():+.1f} +- {1.253*1.4826*np.median(abs(v-v.median()))/len(v)**.5:.1f}  n={len(v)}')
