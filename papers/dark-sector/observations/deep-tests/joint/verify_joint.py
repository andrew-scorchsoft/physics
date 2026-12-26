#!/usr/bin/env python3
"""Read final native angular spectra and independently score all three linear-probe blocks."""
import argparse
import json
import sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
for name in ('likelihood','lensing','bao'):
    sys.path.insert(0,str(HERE.parent/name))
from cmb_likelihood import Planck,read_class
from score_act import from_class,calc
from score_bao import native

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path,help='folder of *_result.json and *_native.dat')
    p.add_argument('--planck',type=Path,default=HERE.parent/'likelihood/planck2018.npz')
    p.add_argument('--act',type=Path,default=HERE.parent/'cache/response.npz')
    p.add_argument('--bao',type=Path,default=HERE.parent/'bao/data')
    p.add_argument('--reference-binary',type=Path,default=HERE.parent/'boltzmann/class-reference')
    p.add_argument('--weak-binary',type=Path,default=HERE.parent/'boltzmann/class-ward')
    p.add_argument('--class-source',type=Path,default=HERE.parent/'boltzmann/class_public-3.3.4')
    args=p.parse_args()
    pl=Planck(args.planck); ac=dict(np.load(args.act))
    data=np.loadtxt(args.bao/'mean.txt',dtype=str,skiprows=1)
    z,y,kinds=data[:,0].astype(float),data[:,1].astype(float),data[:,2]
    cov=np.loadtxt(args.bao/'cov.txt')
    results={}
    for file in sorted(args.results.glob('*_result.json')):
        result=json.loads(file.read_text())
        model=result['model']; pars=result['parameters']
        spectrum=args.results/(model+'_native.dat')
        sky=pl.costs(pl.compress(read_class(spectrum)),pars['A_planck'])
        score=calc(from_class(spectrum),ac)['cmb_corrected']['chi2']
        # Both reconstructed backgrounds share exact H(a) with their parameter-matched reference.
        bg, dist = native(pars,'reference',args,z,kinds)
        delta=y-dist/bg['rs_drag_Mpc']
        bao=delta@np.linalg.solve(cov,delta)
        check=np.r_[sky,score,bao]
        err=abs(check-result['chi2_by_block'])
        if np.max(err)>1.e-4:
            raise ValueError(f'{model} independent likelihood mismatch {err}')
        results[model]=dict(independent_native_total=float(sum(check)),max_block_difference=float(max(err)),
                            direct_CLASS_native_bao=bao,drag_horizon_Mpc=bg['rs_drag_Mpc'],
                            anal_vs_native_distance_relative=bg['native_analytic_distance_max_fraction'])
    (args.results/'independent_check.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))
if __name__=='__main__':
    main()
