"""Cross both Planck pipelines' temperature maps with both masks; also compare the common intersection."""
import json
import os
from pathlib import Path
import struct
import sys
import subprocess
import tempfile
import numpy as np
from astropy_healpix import HEALPix
here=Path(__file__).resolve().parent
dest=Path(sys.argv[1]) if len(sys.argv)>1 else here
hp=HEALPix(nside=64,order='nested')
xyz=np.ascontiguousarray(np.array(hp.healpix_to_xyz(np.arange(12*64**2))).T)
l,b=np.deg2rad([264.021,48.253])
dip=.00336208*xyz@np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
with np.load(dest/'planck_nside64.npz') as f:
    mus={p:f[p+'_mask_fraction']>=.90 for p in ('nilc','commander')}
    signals={p:np.sign(f[p+'_I_K']+dip) for p in ('nilc','commander')}
mus['intersection']=mus['nilc'] & mus['commander']
columns=np.stack([arr for m in mus.values() for arr in (m,m*signals['nilc'],m*signals['commander'])],axis=1).astype(np.int8)
with tempfile.TemporaryDirectory() as d:
    exe=Path(d)/'pairs'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++11',str(here/'sky_pairs.cpp'),'-o',str(exe)],check=True)
    packet=struct.pack('=ii',*columns.shape)+xyz.tobytes()+np.ascontiguousarray(columns).tobytes()
    raw=subprocess.run([str(exe)],input=packet,capture_output=True,check=True).stdout
counts=np.frombuffer(raw,dtype=np.int64).reshape(6,3,3)
out={}
for i,m in enumerate(mus):
    corr=counts[:,i,1:]/counts[:,i,0,None]
    S=np.array([1,1,1,-1])@corr[[3,4,5,1]]
    out[m]={'unmasked_sky':float(mus[m].mean()),'abs_S_by_restored_map':dict(zip(signals,np.abs(S)))}
print(json.dumps(out,indent=2))
