"""Compress the official ACT DR6 v1.2 baseline reconstruction response into 10 bins."""
import argparse
import hashlib
from pathlib import Path
import shutil
import tarfile
import tempfile
from urllib.request import urlretrieve
import numpy as np

URL='https://lambda.gsfc.nasa.gov/data/suborbital/ACT/ACT_dr6/likelihood/data/ACT_dr6_likelihood_v1.2.tgz'
SHA='bbcde3bcacd7c9a97138c4873c8a1217635a18504d15c4f86b1fba39d3601085'
NL=3000  # trim_lmax=2998, lbuffer=2 in the ACT code
TYPES=('tt','ee','bb','te')
SMALL={'clkk_bandpowers_act.txt','binning_matrix_act.txt','covmat_act.txt','covmat_act_cmbmarg.txt','cosmo2017_10K_acc3_lensedCls.dat','cosmo2017_10K_acc3_lenspotentialCls.dat','n0mv_fiducial_lmin600_lmax3000_Lmin0_Lmax4000.txt'}

def load_small(archive):
    data={}
    with tarfile.open(archive,mode='r|gz') as tar:
        for item in tar:
            name=Path(item.name).name
            if name in SMALL:
                data[name]=np.loadtxt(tar.extractfile(item))
    return data


def response(archive,output):
    with archive.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=SHA:raise ValueError('ACT data checksum mismatch')
    raw=load_small(archive); sel=slice(2,-6)
    w=raw['binning_matrix_act.txt'][sel,:NL]
    last=np.flatnonzero(np.any(w!=0,axis=0))[-1]+1
    cmb=raw['cosmo2017_10K_acc3_lensedCls.dat']; kl=raw['cosmo2017_10K_acc3_lenspotentialCls.dat']
    store=dict(w=w,y=raw['clkk_bandpowers_act.txt'][sel],cov=raw['covmat_act.txt'][sel,sel],cov_marg=raw['covmat_act_cmbmarg.txt'][sel,sel])
    ls=cmb[:NL-2,0]
    assert np.array_equal(ls,np.arange(2,NL))
    for i,key in enumerate(TYPES):
        store['fid_'+key]=np.r_[0.,0.,cmb[:NL-2,i+1]*2*np.pi/(ls*(ls+1))]
    assert np.array_equal(kl[:NL-2,0],ls)
    store['fid_kk']=np.r_[0.,0.,kl[:NL-2,5]*np.pi/2]
    norm=raw['n0mv_fiducial_lmin600_lmax3000_Lmin0_Lmax4000.txt'][1,:last]
    scal=np.zeros(last); good=np.any(w[:,:last]!=0,axis=0)
    scal[good]=-2*store['fid_kk'][:last][good]/norm[good]
    if not np.all(np.isfinite(scal)):raise ValueError('invalid ACT response')
    test=np.random.default_rng(417).normal(size=NL); errors=[]
    def project(weight,mat):
        compressed=weight@mat
        left=compressed@test;right=weight@(mat@test)
        errors.append(float(np.max(abs(left-right))/max(np.max(abs(right)),1e-100)))
        return compressed
    with tempfile.TemporaryDirectory() as tmp, tarfile.open(archive,mode='r|gz') as tar:
        for item in tar:
            name=Path(item.name).name
            if name=='norm_correction_matrix_Lmin0_Lmax4000.npy':
                fn=Path(tmp)/'norm.npy'
                with fn.open('wb') as f:shutil.copyfileobj(tar.extractfile(item),f)
                matrices=np.load(fn,mmap_mode='r')
                for i,key in enumerate(TYPES):
                    store['norm_'+key]=project(w[:,:last]*scal,matrices[i,:last,:NL])
            elif name.startswith('N1der_') and name.endswith('_lmin600_lmax3000_full.txt'):
                key=name.split('_')[1].lower()
                mat=np.loadtxt(tar.extractfile(item),max_rows=last)[:,:NL]
                store['N1_'+key]=project(w[:,:last],mat)
    assert len(errors)==9 and max(errors)<2e-12, errors
    for k in ('kk',*TYPES):assert 'N1_'+k in store
    store['projection_error']=np.array(max(errors))
    np.savez_compressed(output,**store)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path,help='Local NASA tarball, downloaded if absent')
    p.add_argument('output',type=Path)
    a=p.parse_args()
    if not a.archive.exists():urlretrieve(URL,a.archive)
    response(a.archive,a.output)
