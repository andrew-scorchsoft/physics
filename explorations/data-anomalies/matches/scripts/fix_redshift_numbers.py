"""Fix the numbers for the old-sloan-redshifts prediction from the FIRST dataset only (MaNGA minus old SDSS redshift).
Set GALDATA as in ../../galaxies, and D4DIR to a folder holding d1.csv to d4.csv from SkyServer DR18:
  select s.plate,s.mjd,s.fiberid,g.d4000_n,g.d4000_n_err from SpecObj s join galSpecIndx g on g.specObjID=s.specObjID
  where s.class='GALAXY' and s.z between 0.005 and 0.16 and s.plate between A and B
with A,B = 0,700 / 701,1400 / 1401,2100 / 2101,3100."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'galaxies', 'scripts'))
import numpy as np, manga, sdss
from scipy.spatial import cKDTree
from common import C, unit, clip
np.seterr(all='ignore')
A = np.vstack([np.genfromtxt(f"{os.environ['D4DIR']}/d{i}.csv", delimiter=',', skip_header=2) for i in (1, 2, 3, 4)])
D = {(int(a), int(b), int(c)): e for a, b, c, e in A[:, :4]}
m, *_ = manga.load('all'); d = sdss.load('all'); z = m['nsa_z']
ds, i = cKDTree(unit(d['ra'], d['dec'])).query(unit(m['objra'], m['objdec']))
y = C*(m['stellar_z']-d['z'][i])/(1+z); k = (ds < np.radians(3/3600)) & (abs(C*(z-d['z'][i])) < 200) & (abs(y) < 200) & (m['snr_med_r'] > 5)
q = np.array([D.get((int(d['plate'][j]), int(d['mjd'][j]), int(d['fiberid'][j])), np.nan) for j in i]); s = d['velDisp'][i]
def ms(v): v = v[np.isfinite(v)]; v = v[clip(v)]; return f'{v.mean():+.2f} +- {v.std()/len(v)**.5:.2f} km/s, sd {v.std():.1f}, n={len(v)}'
for a, b in [(1, 1.4), (1.4, 1.6), (1.6, 1.8), (1.8, 1.9), (1.9, 2.1)]: print('d4000_n', a, b, ms(y[k & (q >= a) & (q < b)]))
for a, b in [(70, 150), (150, 200), (200, 250), (250, 400)]: print('d4000_n > 1.8, star speed', a, b, ms(y[k & (q > 1.8) & (s >= a) & (s < b)]))
