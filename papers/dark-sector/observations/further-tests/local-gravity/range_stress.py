#!/usr/bin/env python3
"""Propagate the designer templates through four matched 8 and 20 Mpc field realisations.

Usage: python range_stress.py /path/to/zenodo/tarballs
Requires the compact primary data from prepare_warps.py in the script directory.
"""
import argparse
import csv
import io
import json
from pathlib import Path
import numpy as np
from warp_refit import coupling, posterior, rule, summarise
from prepare_warps import record


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archives',type=Path)
    args=ap.parse_args(); out=Path(__file__).resolve().parent
    with np.load(out/'warp_measurements.npz') as f:
        data={k:f[k] for k in f.files}
    grid=np.r_[np.linspace(0,.002,101),np.linspace(.002,.006,21)[1:],np.geomspace(.006,.02,12)[1:]]
    # The shape of the null posterior does not depend on the sampled field realisation.
    quad=rule(data,3)
    # Four explicit matched seeds identify the contribution of changing range.
    original=data['signal_index']; sg=data['size_factor']; records=[]
    profiles={'constant':np.ones(len(original))}
    for xi in (1.2,1.8):
        present,at_z=coupling(xi,data['redshift']); profiles[str(xi)]=at_z/present
    for seed in (1,2,3,4):
        bounds={}
        for distance in (8,20):
            tag=f's{seed}_lam{distance}'
            name=f'signals/Signals_warp_FULL_{tag}.0.dat'
            signals=np.genfromtxt(io.BytesIO(record(args.archives,'signals',name)))[original]
            valid=np.arange(15)[None,:]<signals[:,2,None]
            row,k=np.nonzero(valid & (signals[:,3:18]>0))
            subset=dict(data,row=row,weight=signals[row,k+3],mean=signals[row,k+18]*sg[row],
                        variance=signals[row,k+33]*sg[row]**2)
            ref=json.loads(record(args.archives,'inference',f'inference/t/sgfull_{tag}_all.json'))['q95']
            for name,shape in profiles.items():
                lp=posterior(subset,shape,grid,quad)
                q95=summarise(grid,lp)[0][2]
                if name=='constant' and abs(q95/ref-1)>.015:
                    raise RuntimeError(f'failed published control {tag} {q95} {ref}')
                bounds[distance,name]=q95
                records.append(dict(seed=seed,range_Mpc=distance,history=name,q95=q95,
                                    published_constant=ref if name=='constant' else '',
                                    ratio_20_to_8=q95/bounds[8,name] if distance==20 else ''))
        print(seed,records[-1],flush=True)
    with (out/'range_stress.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=records[0],lineterminator='\n');writer.writeheader();writer.writerows(records)


if __name__=='__main__':
    main()
