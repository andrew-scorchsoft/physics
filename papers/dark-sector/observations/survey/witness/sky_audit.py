"""Audit separately masked vs common-sample CHSH estimates on public WMAP DR5 data.
Python dependencies: numpy, scipy, astropy and astropy-healpix.
Use python sky_audit.py [data_directory]. See prepare_sky.py to rebuild the compact data cache.
A fixed geometry from Dale et al. (2025), Table 2. No search over geometries.
"""
import json
import sys
from pathlib import Path

import numpy as np
from astropy_healpix import HEALPix
from scipy.spatial.transform import Rotation

dest=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
with np.load(dest/'wmap_nside64.npz') as cache:
    temp,raw_mask=cache['V'],cache['KQ85']
assert np.all(np.isfinite(temp)) and np.all((raw_mask>=0)&(raw_mask<=1))
mask=raw_mask>=.5
hp=HEALPix(nside=64,order='nested')
l,b=np.radians([263.99,48.26])
axis=np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
pix_dir=np.array(hp.healpix_to_xyz(np.arange(len(mask)))).T
dipole=3.355*(pix_dir@axis)  # mK; published directions and speed
fields={'V residual':temp,'classical dipole':dipole,'V residual + dipole':temp+dipole}
signs={name:np.where(value>=0,1,-1).astype(np.int8) for name,value in fields.items()}
angle=np.deg2rad([0,90,-133,135])
vertices=np.stack([np.cos(angle),np.sin(angle),np.zeros(4)],axis=1)
pair_ids=np.array([[0,2],[0,3],[1,2],[1,3]])
chsh_sign=np.array([1,1,1,-1])
N_BATCH=64
PER_BATCH=32768
rng=np.random.default_rng(20261205)
all_chunks=[]
for _ in range(N_BATCH):
    rot=Rotation.random(PER_BATCH,random_state=rng)
    sky=np.einsum('nij,pj->npi', rot.as_matrix(), vertices)
    pix=hp.xyz_to_healpix(*sky.transpose(2,0,1))
    four=mask[pix].all(axis=1)
    pairs=mask[pix][:,pair_ids].all(axis=2)
    chunk={}
    for name,sig in signs.items():
        products=sig[pix][:,pair_ids].prod(axis=2)*chsh_sign
        individual=products.sum(axis=1)
        assert np.all(np.abs(individual)==2)
        chunk[name]={
            'sep':np.stack([(products*pairs).sum(axis=0),pairs.sum(axis=0)]),
            'common':np.array([individual[four].sum(),four.sum()]),
            'all':np.array([individual.sum(),len(individual)])}
    all_chunks.append(chunk)
def summary(terms):
    totals=np.sum(terms,axis=0)
    stat=(totals[0]/totals[1]).sum()
    jk=np.stack([(totals-t)[0]/(totals-t)[1] for t in terms]).reshape(N_BATCH,-1).sum(axis=1)
    return {'S':float(stat),'MC_SE':float(np.sqrt((N_BATCH-1)*np.mean((jk-jk.mean())**2))),
            'counts':totals[1].tolist()}
print(json.dumps({'source':'WMAP 9-year foreground-reduced V band and KQ85, NASA LAMBDA',
  'nside':64,'unmasked_fraction':float(mask.mean()),'rotations':PER_BATCH*N_BATCH,
  'pair_angles_deg':[133,135,137,45],'seed':20261205,
  'estimates':{name:{region:summary([c[name][region] for c in all_chunks]) for region in ('sep','common','all')} for name in signs}},indent=2))
