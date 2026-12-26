"""Test selection, split-reconstruction and redshift-distance systematics of environmental proxies."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from environmental_field import targets, vectors, observed_tracers, comparison, LARGE, GC


def sign(a,b,n,sel):
    pa=np.einsum('ij,ij->i',a,n)
    pb=np.einsum('ij,ij->i',b,n)
    mask=sel & (pa!=0)&(pb!=0)
    return {'n':int(mask.sum()),'sign_flip_rate':float(np.mean(np.sign(pa[mask])!=np.sign(pb[mask])))}


def tangent(v,sky):
    return v-np.einsum('ij,ij->i',v,sky)[:,None]*sky


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('warp_dir',type=Path);p.add_argument('manticore',type=Path);p.add_argument('twompp',type=Path)
    p.add_argument('proxy',type=Path)
    a=p.parse_args();pm=np.load(a.proxy)
    rows,xyz,n,ref=targets(a.warp_dir)
    assert np.array_equal(rows,pm['signal_row'])
    r=np.linalg.norm(xyz,axis=1)
    sky=xyz/r[:,None];ex=pm['min_cluster_r_over_r200']
    a8=pm['8Mpc_400'];al=pm['long_400']
    data={}
    for dist,ratio in [(100,2),(150,2),(200,2),(150,1),(150,3)]:
        keep=(r<dist)&(ex>ratio)
        data[f'range_r{dist}_R200x{ratio}']=comparison(tangent(a8,sky),tangent(al,sky),n,keep)
    keep=pm['tracer_window']
    for h,cut,inner in [(68.1,-24.6,2),(73,-24.6,2),(70,-25,2),(70,-24.6,4)]:
        v,nn,meta=observed_tracers(a.twompp,xyz,hubble=h,abs_cut=cut,inner_radius=inner)
        sel=keep&(nn>0)
        data[f'tracer_H{h}_MK{cut}_rmin{inner}']=dict(sources=meta['source_count'],
            change_vs_fiducial=sign(pm['bright_K'],v[1],n,sel),
            comparison_to_published=sign(-v[1],ref[:,None]*n,n,sel))
    # Independent direct halo-by-halo implementation: posterior average with
    # a multiplicity weight 1/80, without per-realisation vector storage.
    indices=np.arange(0,len(rows),17)
    clusters={name:np.zeros((len(indices),3)) for name in ['fid8','fidlong','strict8','strictlong']}
    strict_pos, strict_mass = [], []
    with h5py.File(a.manticore) as f:
        for i in np.flatnonzero(f['summary/in_fiducial'][:]):
            g=f[f'posterior/association_{i}']
            dobs=g['dist'][:]; masses=g['masses'][:]; use=(dobs<400)
            pnt=dobs[:,None]*vectors(g['ra'][:],g['dec'][:])[0]
            strict=f['summary/in_strict'][i]
            if strict:
                strict_pos.append(pnt[use]); strict_mass.append(masses[use])
            for j,t in enumerate(xyz[indices]):
                diff=pnt-t; d=np.linalg.norm(diff,axis=1)
                for size,lam in [('8',8.),('long',LARGE)]:
                    w=(GC/80)*masses/d**3*(1+d/lam)*np.exp(-d/lam)*use
                    vector=w@diff
                    clusters['fid'+size][j]+=vector
                    if strict:clusters['strict'+size][j]+=vector
    # The sky-coordinate columns are stored as float32, rounding the positions.
    valid=(r[indices]<150)&(ex[indices]>2)
    for label,current in [('8',a8),('long',al)]:
        refpos=current[indices][valid]
        independent=clusters['fid'+label][valid]
        frac=np.linalg.norm(independent-refpos,axis=1)/np.linalg.norm(refpos,axis=1)
        assert max(frac)<.001
        data['cartesian_equatorial_direct_'+label]=float(max(frac))
        data['source_strict_vs_fiducial_'+label]=sign(clusters['strict'+label],clusters['fid'+label],n[indices],valid)
    # Full inner sample for the two common source selections.
    inside=(r<150)&(ex>2)
    src=np.vstack(strict_pos)
    mass=np.concatenate(strict_mass)
    for label,lam,current in [('8',8.,a8),('long',LARGE,al)]:
        stricter=np.zeros_like(xyz)
        for i in np.flatnonzero(inside):
            diff=src-xyz[i];dist=np.linalg.norm(diff,axis=1);q=dist/lam
            stricter[i]=((GC/80)*mass*np.exp(-q)*(1+q)/dist**3)@diff
        data['strict_vs_fiducial_all_inner_'+label]=sign(stricter,current,n,inside)
    ratio=1-0.00010101013958674354
    phase=.265/(.265+.049)
    data['conditional_linear_source_ratio']={'baryon_tracer':.999*ratio,'phase_tracer':.999,
                 'matter_tracer':.999*ratio/(1-phase+phase*ratio)}
    data['Yukawa_kernel_suppression']= {str(k): k*k/(k*k+LARGE**-2) for k in [.01,.1,1.]}
    Path(__file__).with_name('sensitivity.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main()
