#!/usr/bin/env python3
"""Marginalise a separate fair sign for each galaxy's predicted warp, retaining its magnitude distribution."""
import csv
from pathlib import Path
import numpy as np
from coherent_fields import fit


def main():
    out=Path(__file__).resolve().parent
    with np.load(out/'coherent_input.npz') as f: d=dict(f)
    # Equal probability for the released sign and its reflection in each individual galaxy.
    # This leaves every null likelihood unchanged and removes the signed cross-correlation.
    d['row']=np.tile(d['row'],2);d['variance']=np.tile(d['variance'],2)
    d['weight']=np.tile(.5*d['weight'],2);d['mean']=np.r_[d['mean'],-d['mean']]
    records=[];grid=np.r_[np.linspace(0,.004,101),np.linspace(.0045,.008,8),np.geomspace(.008,.02,7)[1:]]
    for name in ('constant','1.2','1.8'):
        for kind in ('fid','reff'):
            result,_,_=fit(d,name,kind,0,100,grid)
            records.append(result);print(name,kind,result['q95'],flush=True)
    with (out/'orientation_results.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=records[0],lineterminator='\n');w.writeheader();w.writerows(records)


if __name__=='__main__':
    main()
