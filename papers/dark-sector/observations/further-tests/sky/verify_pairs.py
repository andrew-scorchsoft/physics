"""Independent check using SciPy's weighted kd-tree pair counts for NILC at two binned separations."""
from pathlib import Path
import json
import sys
import numpy as np
from astropy_healpix import HEALPix
from scipy.spatial import cKDTree
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
with np.load(root/'planck_nside64.npz') as f:
    mask=f['nilc_mask_fraction']>=.90
    residual=f['nilc_I_K'][mask]
hp=HEALPix(nside=64,order='nested')
xyz=np.array(hp.healpix_to_xyz(np.flatnonzero(mask))).T
l,b=np.radians([264.021,48.253])
d=xyz@np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
tree=cKDTree(xyz)
weights=np.where(residual+.00336208*d>=0,1.,-1.)
r=2*np.sin(np.deg2rad([44,46,132,134])/2)
n=tree.count_neighbors(tree,r,cumulative=False)
c=tree.count_neighbors(tree,r,weights=weights,cumulative=False)
with open(root/'results.json') as f: target=json.load(f)
ys=target['pairs']['nilc']['masked']
for a,idx in [(45,1),(133,3)]:
    k=target['bin_centres_deg'].index(a)
    # Both ordered orientations are included by count_neighbors.
    assert int(n[idx])==2*ys['n'][k]
    assert abs(c[idx]/n[idx]-ys['fields']['restored']['correlations'][k])<1e-13
    print(a,'deg: cross-checked',int(n[idx]//2),'pairs and correlation',c[idx]/n[idx])
