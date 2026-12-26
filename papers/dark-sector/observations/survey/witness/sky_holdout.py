"""Independent angle-bin and orientation control. Uses separate pairs, sampled from unit vectors."""
import json
import sys
from pathlib import Path
import numpy as np
from astropy_healpix import HEALPix

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
with np.load(root/'wmap_nside64.npz') as files:
    arrays={k:files[k] for k in files.files}
hp=HEALPix(nside=64,order='nested')
centres=np.array(hp.healpix_to_xyz(np.arange(12*64**2))).T
l,b=np.deg2rad([263.99,48.26])
direction=np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
dip=3.355*(centres@direction)
fields={'dipole':dip,'Galactic pole':centres[:,2],'Galactic plane (l=0)':centres[:,0],
        'Q + dipole':arrays['Q']+dip,'V + dipole':arrays['V']+dip}
# Fix sign(0)=+1 for every map, including dipoles evaluated at a pixel exactly on the equator.
signs=np.stack([np.where(f>=0,1,-1) for f in fields.values()])
masks={'KQ85':arrays['KQ85']>=.5,'KQ75':arrays['KQ75']>=.5,'full':np.ones(len(dip),bool)}
angles=np.array([133,135,137,45]); sense=np.array([1,1,1,-1])
seed=647918; rng=np.random.default_rng(seed)
batches=64; points=16384
# For each angle and block, accumulate numerators for all fields and a denominator per mask.
batch_num=np.zeros((batches,4,len(masks),len(fields)))
batch_den=np.zeros((batches,4,len(masks),1))
for k in range(batches):
    for j,angle in enumerate(angles):
        x=rng.normal(size=(points,3)); x/=np.linalg.norm(x,axis=1)[:,None]
        v=rng.normal(size=(points,3)); v-=np.sum(v*x,axis=1)[:,None]*x
        v/=np.linalg.norm(v,axis=1)[:,None]
        # Distant pixel pairs isotropic on the sphere, conditional on a two-degree bin.
        low,high=np.cos(np.deg2rad([angle+1,angle-1]))
        z=rng.uniform(low,high,points)[:,None]
        y=z*x+np.sqrt(1-z*z)*v
        ia,ib=hp.xyz_to_healpix(*x.T),hp.xyz_to_healpix(*y.T)
        products=signs[:,ia]*signs[:,ib]*sense[j]
        for g,mask in enumerate(masks.values()):
            take=mask[ia]&mask[ib]
            batch_num[k,j,g]=products[:,take].sum(axis=1)
            batch_den[k,j,g,0]=take.sum()
nu,den=batch_num.sum(axis=0),batch_den.sum(axis=0)
est=(nu/den).sum(axis=0)
jk=((nu-batch_num)/(den-batch_den)).sum(axis=1)
err=np.sqrt((batches-1)*((jk-jk.mean(axis=0))**2).mean(axis=0))
print(json.dumps({'seed':seed,'pairs_per_bin':points*batches,'angles':angles.tolist(),
                  'bin_width_deg':2,'MC_uncertainty_only':True,
                  'estimates':{mask:{field:{'S':est[g,h],'MC_SE':err[g,h]} for h,field in enumerate(fields)} for g,mask in enumerate(masks)}},indent=2))
