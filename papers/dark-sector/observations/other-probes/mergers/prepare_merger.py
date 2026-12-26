#!/usr/bin/env python3
"""Prepare matched sky positions and halo profiles from the CANUCS Bullet Cluster posterior."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import numpy as np


EXPECTED={'best.par':'18db687856472bdcb919af17a1850f9124d5f06ff2ac583220e90043f9313336',
          'bayes.dat':'a9e0cb8b2600c85ad5c5246f31f3ff11a59e77eccedbc3038f55ebed5f896feb'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input_dir',type=Path);a=p.parse_args()
    out=Path(__file__).resolve().parent
    for name,digest in EXPECTED.items():
        if hashlib.sha256((a.input_dir/name).read_bytes()).hexdigest()!=digest: raise ValueError(f'checksum mismatch {name}')
    par=(a.input_dir/'best.par').read_text();data=np.loadtxt(a.input_dir/'bayes.dat')
    def item(n):
        body=re.search(r'^potential O'+str(n)+r'\n(.*?)\n\s*end',par,re.M|re.S)[1]
        return {v.split()[0]:float(v.split()[1]) for v in body.splitlines() if len(v.split())>1}
    p3=item(3);arc=2000/p3['cut_radius']; p6=item(6); p9=item(9);bcg=np.array([p6['x_centre'],p6['y_centre']]);
    d=(bcg-data[:,14:16])*arc;n=len(data)
    # Each consecutive generation has ten parallel chains. Stratify across all generations, then randomly select one of the ten chains.
    rng=np.random.default_rng(260105); indices=np.round(np.linspace(0,n//10-1,1200)).astype(int)*10+rng.integers(0,10,1200)
    first=len(indices); unused=np.setdiff1d(np.arange(n),indices)
    indices=np.r_[indices,rng.choice(unused,6000-first,replace=False)]
    x=data[indices]; output=dict(dx=d[indices,0],dy=d[indices,1],core=x[:,18]*arc,sigma=x[:,19],BCG_sigma=x[:,22]);
    for lab,offset in [('H1',2),('H2',8)]:
        output[lab+'x']=(x[:,offset]-bcg[0])*arc;output[lab+'y']=(x[:,offset+1]-bcg[1])*arc
        output[lab+'e']=x[:,offset+2];output[lab+'pa']=x[:,offset+3]
        output[lab+'c']=x[:,offset+4]*arc;output[lab+'s']=x[:,offset+5]
    for lab,val in [('H4x',(p9['x_centre']-bcg[0])*arc),('H4y',(p9['y_centre']-bcg[1])*arc)]:output[lab]=np.full(len(indices),val)
    output['H3e']=x[:,16];output['H3pa']=x[:,17];output['H4e']=x[:,25];output['H4pa']=x[:,26];
    output['H4c']=x[:,27]*arc;output['H4s']=x[:,28];output['source_draw']=indices
    np.savez_compressed(out/'merger_draws.npz',**output)
    summary=dict(posterior_rows=n,used_rows=len(indices),sensitivity_draws=first,kpc_per_arcsec=arc,BCG_arcsec=bcg.tolist(),z=.296,
                 quantiles=[.025,.16,.5,.84,.975],delta_west_kpc=np.quantile(d[:,0],[.025,.16,.5,.84,.975]).tolist(),
                 delta_north_kpc=np.quantile(d[:,1],[.025,.16,.5,.84,.975]).tolist(),
                 radial_kpc=np.quantile(np.linalg.norm(d,axis=1),[.025,.16,.5,.84,.975]).tolist(),
                 H3_core_kpc=np.quantile(data[:,18]*arc,[.16,.5,.84]).tolist(),H3_sigma_kms=np.quantile(data[:,19],[.16,.5,.84]).tolist(),
                 corr_core_vs_BCG_sigma=float(np.corrcoef(data[:,18],data[:,22])[0,1]), hashes=EXPECTED)
    (out/'merger_measurement.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':main()
