"""Reanalyse Planck NILC/Commander PR3 using exhaustive binned pair counts and a common rotation test."""
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import numpy as np
from scipy.spatial.transform import Rotation
from astropy_healpix import HEALPix

HERE=Path(__file__).resolve().parent
root=Path(sys.argv[1]) if len(sys.argv)>1 else HERE
prods=('nilc','commander')
hp=HEALPix(nside=64,order='nested')
centres=np.ascontiguousarray(np.array(hp.healpix_to_xyz(np.arange(12*64**2))).T)
l,b=np.deg2rad([264.021,48.253])
axis=np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
dipole=0.00336208 * (centres@axis)  # thermodynamic kelvin
bins=[43,45,47,133,135,137]
geometry={'primary':[133,135,137,45], 'complement':[43,45,47,135]}
fields={}; mask={}; rotation_fields={}
with np.load(root/'planck_nside64.npz') as cache:
    for name in prods:
        arr=cache[name+'_I_K']; frac=cache[name+'_mask_fraction']
        assert np.isfinite(arr).all() and np.all((frac>=0)&(frac<=1))
        mask[name]=frac >= .90
        fields[name]={'residual':arr, 'dipole':dipole, 'restored':arr+dipole,
                      'dipole_north':centres[:,2], 'dipole_plane':centres[:,0]}
        fields[name]={k:np.where(v>=0,1,-1).astype(np.int8) for k,v in fields[name].items()}
        rotation_fields[name]=dict(fields[name])
        rotation_fields[name]['soft_dipole']=np.clip(dipole/0.000570,-1.,1.)
        rotation_fields[name]['soft_restored']=np.clip((arr+dipole)/0.000570,-1.,1.)
def all_pairs():
    columns={}
    for product in prods:
        for sky_region,accepted in [('full',np.ones(len(centres),bool)),('masked',mask[product])]:
            columns[(product,sky_region,'N')]=accepted.astype(np.int8)
            for name,sig in fields[product].items(): columns[(product,sky_region,name)]=(sig*accepted).astype(np.int8)
    val=np.ascontiguousarray(np.stack(list(columns.values()),axis=1))
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bin'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++11',str(HERE/'sky_pairs.cpp'),'-o',str(exe)],check=True)
        packet=struct.pack('=ii',len(centres),len(columns))+centres.tobytes()+val.tobytes()
        raw=subprocess.run([str(exe)],input=packet,capture_output=True,check=True).stdout
    array=np.frombuffer(raw,dtype=np.int64).reshape(6,len(columns))
    out={}
    for product in prods:
        out[product]={}
        for region in ('full','masked'):
            idx=list(columns).index((product,region,'N'))
            n=array[:,idx]; stats={}
            for j,field in enumerate(fields[product],1):
                corr=array[:,idx+j]/n
                stat={}
                for g,group in geometry.items():
                    rows=[bins.index(a) for a in group]
                    stat[g]=float(np.dot(corr[rows],[1,1,1,-1]))
                stats[field]={'correlations':corr.tolist(),'S':stat}
            out[product][region]={'n':n.tolist(),'fields':stats}
    return out

def joint_rotations():
    rng=np.random.default_rng(20261206)
    result={}
    for key,angles in [('primary',[0,90,-133,135]),('complement',[0,90,43,-45])]:
        phi=np.deg2rad(angles)
        base=np.array([np.cos(phi),np.sin(phi),np.zeros(4)]).T
        pair_idx=np.array([[0,2],[0,3],[1,2],[1,3]])
        batch_list={p:[] for p in prods}
        for _ in range(32):
            mats=Rotation.random(32768,random_state=rng).as_matrix()
            xyz=np.einsum('nij,pj->npi',mats,base)
            pix=hp.xyz_to_healpix(*xyz.transpose(2,0,1))
            for p in prods:
                both=mask[p][pix][:,pair_idx].all(axis=2); joint=mask[p][pix].all(axis=1)
                outputs=[joint.sum(),*both.sum(axis=0)]
                for field,sig in rotation_fields[p].items():
                    v=sig[pix]
                    c=v[:,pair_idx].prod(axis=2)*[1,1,1,-1]
                    if field.startswith('soft_'):
                        assert np.all(np.abs(c.sum(axis=1))<=2+1e-12)
                    else:
                        assert np.all(np.abs(c.sum(axis=1))==2)
                    outputs.extend([c[joint].sum(),*(c*both).sum(axis=0)])
                batch_list[p].append(outputs)
        stores={}
        for p,batches in batch_list.items():
            arr=np.asarray(batches)
            def summary(vals):
                n=vals[:5]; data=vals[5:].reshape(-1,5)
                stats=data/n
                return np.stack([stats[:,0],stats[:,1:].sum(axis=1)],axis=1),n
            tot=arr.sum(axis=0); stat,n=summary(tot)
            jk=np.array([summary(tot-row)[0] for row in arr]); sem=np.sqrt((len(arr)-1)*np.var(jk,axis=0))
            stores[p]={'common_n':int(n[0]), 'pair_n':n[1:].tolist(), 'overlap_bound':float(4-2*n[0]/max(n[1:])),
                       'scores':{fld:{'S_common':s[0],'SE_common':u[0],'S_pair':s[1],'SE_pair':u[1]}
                                 for fld,s,u in zip(rotation_fields[p],stat,sem)}}
        result[key]=stores
    return result
print(json.dumps({'bin_centres_deg':bins, 'half_width_deg':1.,'rotations_per_geometry':1048576,
      'unmasked_fraction':{p:float(mask[p].mean()) for p in prods},'pairs':all_pairs(),'rotations':joint_rotations()},indent=2))
