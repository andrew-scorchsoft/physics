"""All eligible pixel pairs, soft map: reproduce Table 3's uncertainty-aware scale."""
from pathlib import Path
import struct,sys,subprocess,os,tempfile,json
import numpy as np
from astropy_healpix import HEALPix
here=Path(__file__).resolve().parent
root=Path(sys.argv[1]) if len(sys.argv)>1 else here
hp=HEALPix(nside=64,order='nested')
xyz=np.ascontiguousarray(np.array(hp.healpix_to_xyz(np.arange(12*64**2))).T)
l,b=np.deg2rad([264.021,48.253])
dip=0.00336208*xyz@np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
epsilon=0.000570
keys=('nilc','commander')
cols=[]
with np.load(root/'planck_nside64.npz') as f:
    for k in keys:
        m=(f[k+'_mask_fraction']>=.90)
        cols.extend([m,m*np.clip(dip/epsilon,-1,1),m*np.clip((f[k+'_I_K']+dip)/epsilon,-1,1)])
vals=np.ascontiguousarray(np.column_stack(cols),dtype=np.float64)
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'pairs'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++11',str(here/'sky_pairs.cpp'),'-o',str(exe)],check=True)
    packet=struct.pack('=ii',len(xyz),-vals.shape[1])+xyz.tobytes()+vals.tobytes()
    result=subprocess.run([str(exe)],input=packet,capture_output=True,check=True)
sums=np.frombuffer(result.stdout,dtype=float).reshape(6,2,3)
result={}
for j,k in enumerate(keys):
    n=sums[:,j,0]; cor=sums[:,j,1:]/n[:,None]
    result[k]={}
    for g,idx in [('primary',[3,4,5,1]),('complement',[0,1,2,4])]:
        S=np.array([1,1,1,-1])@cor[idx]
        result[k][g]={'dipole':S[0],'restored':S[1]}
print(json.dumps({'epsilon_K':epsilon,'exact_pixel_pair_S':result},indent=2))
