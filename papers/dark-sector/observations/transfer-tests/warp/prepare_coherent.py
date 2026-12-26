#!/usr/bin/env python3
"""Join release halo/sky geometry to the previous checksum-verified 8 Mpc warp input."""
import argparse
import hashlib
import io
from pathlib import Path
import tarfile
import numpy as np


G = 4.300917270e-6  # kpc (km/s)^2 / Msun
CATALOGUE_HASH='3a8f8334a804ac0f9cf08d0443ba34b0abf39df53ec50c8a07b11c01f06df2ce'


def directions(ra,dec,position_angle):
    ra,dec,pa=np.radians([ra,dec,position_angle]); zero=np.zeros_like(ra)
    east=np.stack((-np.sin(ra),np.cos(ra),zero),axis=1)
    north=np.stack((-np.sin(dec)*np.cos(ra),-np.sin(dec)*np.sin(ra),np.cos(dec)),axis=1)
    los=np.stack((np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)),axis=1)
    # Matches measure_all.py: z=dN sin(phi) - dE cos(phi).
    normal=north*np.sin(pa)[:,None]-east*np.cos(pa)[:,None]
    assert np.max(np.abs(np.sum(normal*los,axis=1)))<1e-12
    assert np.max(np.abs(np.sum(normal**2,axis=1)-1))<1e-12
    return normal,los


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('warps',type=Path);p.add_argument('catalogue_archive',type=Path)
    args=p.parse_args(); out=Path(__file__).resolve().parent
    with np.load(args.warps) as f: data=dict(f)
    if hashlib.sha256(args.catalogue_archive.read_bytes()).hexdigest()!=CATALOGUE_HASH:
        raise ValueError('catalogue checksum mismatch')
    with tarfile.open(args.catalogue_archive) as f:
        cat=np.load(io.BytesIO(f.extractfile('catalogue/warp_halos.npy').read()))[data['signal_index']]
    if max(abs(cat[:,2]-data['distance']))>2e-5:
        raise ValueError('catalogue row mismatch')
    n,los=directions(cat[:,0],cat[:,1],cat[:,5]); r=los*(cat[:,2]/200)[:,None]
    # External gravitating matter alone gives a harmonic potential inside the sample:
    # a constant acceleration plus a symmetric tidal matrix. The isotropic trace
    # is radial about the observer and has zero projected effect in these edge-on disks.
    tide=[]
    for basis in (np.diag([1.,-1.,0.]),np.diag([0.,1.,-1.])):
        tide.append(np.einsum('ij,ij->i',n,r@basis))
    for i,j in ((0,1),(0,2),(1,2)):
        tide.append(n[:,i]*r[:,j]+n[:,j]*r[:,i])
    basis=np.c_[n,np.stack(tide,axis=1)]
    # Eq. (6) of Desmond and Ferreira. The coefficient is w1 per (km/s)^2/kpc of
    # projected external acceleration. Per-galaxy S includes disk self-gravity.
    gamma=.5; length=3*cat[:,4]; rs=10**cat[:,11]; rho=10**cat[:,13]
    response=-data['size_factor']*gamma*(3-gamma)/((1+gamma)*(2+gamma))*((length/rs)**gamma)/(4*np.pi*G*rho*length)
    if len(data['w'])!=3968 or np.linalg.matrix_rank(basis)!=8:
        raise ValueError('incorrect sample or geometry rank')
    np.savez_compressed(out/'coherent_input.npz',w=data['w'],error=data['error'],row=data['row'],
        weight=data['weight'],mean=data['mean'],variance=data['variance'],redshift=data['redshift'],
        reff=data['reff'],basis=basis,response=response)


if __name__=='__main__':
    main()
