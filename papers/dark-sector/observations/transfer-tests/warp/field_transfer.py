#!/usr/bin/env python3
"""Measure overlap of real, seed-matched 8 and 20 Mpc forward models with smooth sky modes.

Usage: python field_transfer.py <previous_warp_measurements.npz> <dfw_signals.tar.gz>
"""
import argparse
import csv
import io
import hashlib
from pathlib import Path
import tarfile
import numpy as np


SIGNALS_HASH='056fbb128efade3b2ed0029777a619f3880b8afa51a09fa7fbadc0206bc46885'


def wpred(archive,name,idx,scale):
    f=np.genfromtxt(io.BytesIO(archive.extractfile(name).read()))[idx]
    active=np.arange(15)[None,:]<f[:,2,None]
    return scale*np.sum(np.where(active,f[:,3:18]*f[:,18:33],0),axis=1)


def fit_fraction(X,y):
    fit=X@np.linalg.lstsq(X,y,rcond=None)[0]
    return np.sum(fit**2)/np.sum(y**2)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('warps',type=Path);p.add_argument('signals',type=Path)
    args=p.parse_args();out=Path(__file__).resolve().parent
    with np.load(out/'coherent_input.npz') as d: X=d['response'][:,None]*d['basis']
    with np.load(args.warps) as d: idx=d['signal_index']; scale=d['size_factor']
    if hashlib.sha256(args.signals.read_bytes()).hexdigest()!=SIGNALS_HASH: raise ValueError('signals checksum mismatch')
    rec=[]; differences=[]
    with tarfile.open(args.signals) as archive:
        for seed in (1,2,3,4):
            a,b=(wpred(archive,f'signals/Signals_warp_FULL_s{seed}_lam{L}.0.dat',idx,scale) for L in (8,20))
            delta=b-a
            differences.append(delta)
            for name,select in [('all',np.ones(len(a),bool)),('remove_top_1pct_8Mpc',np.abs(a)<np.quantile(np.abs(a),.99))]:
                y0=a[select];y1=b[select];dy=delta[select];Xc=X[select]
                c=y0@y1/np.linalg.norm(y0)/np.linalg.norm(y1)
                bsc=(y0@y1)/(y0@y0)
                rec.append(dict(seed=seed,sample=name,n=len(y0),cosine8to20=c,
                             rms20_over_rms8=np.linalg.norm(y1)/np.linalg.norm(y0),linear_gain=bsc,
                             residual_fraction_after_global_scaling=np.sum((y1-bsc*y0)**2)/np.sum(y1**2),
                             delta_bulk_fraction=fit_fraction(Xc[:,:3],dy),delta_bulk_tide_fraction=fit_fraction(Xc,dy),
                             released8_bulk_tide_fraction=fit_fraction(Xc,y0),released20_bulk_tide_fraction=fit_fraction(Xc,y1)))
        published=[wpred(archive,f'signals/Signals_warp_NoScreen_{j}.dat',idx,scale) for j in (0,4,9,19)]
        differences.extend(np.diff(published,axis=0))
    np.savez_compressed(out/'transfer_basis.npz',columns=np.stack(differences,axis=1))
    with (out/'field_transfer.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rec[0],lineterminator='\n');w.writeheader();w.writerows(rec)
    print('wrote',len(rec),'rows')


if __name__=='__main__':
    main()
