#!/usr/bin/env python3
"""Correct high-dimensional Laplace integrals along the amplitude grid with independent scrambles."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import logsumexp
from check_integration import corrections


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--power',type=int,default=11);args=ap.parse_args()
    out=Path(__file__).resolve().parent;d=dict(np.load(out/'coherent_input.npz'));d['transfer']=np.load(out/'transfer_basis.npz')['columns']
    g=np.genfromtxt(out/'transfer_grid.csv',names=True,deletechars='',delimiter=',');A=g['A'];sums=[];audit=[]
    nodes=np.array([0,.00015,.0003,.00045,.0006,.0009,.0012,.0015,.0018,.0022,.0026,.0032,.004,.005,.006])
    for history in ('1.2','1.8'):
        for radius in ('fid','reff'):
            c=corrections(d,history,radius,15,nodes,args.power); audit.extend(c)
            # The correction beyond A=.006 is held fixed; check the posterior mass of that region.
            lp0=g[f'{history}_{radius}_15_100_log_marginal']; per=np.array([r['log_laplace_correction'] for r in c]).reshape(-1,2)
            qs=[]
            for correction in (per[:,0],per[:,1],logsumexp(per,axis=1)-np.log(2)):
                lp=lp0+np.interp(A,nodes,correction);integ=cumulative_trapezoid(np.exp(lp-lp.max()),A,initial=0);cdf=integ/integ[-1]
                qs.append(np.interp(.95,cdf,A))
            loo=logsumexp(per[::2],axis=1)-np.log(2); lp=lp0+np.interp(A,nodes[::2],loo);iv=cumulative_trapezoid(np.exp(lp-lp.max()),A,initial=0);q_coarse=np.interp(.95,iv/iv[-1],A)
            sums.append(dict(history=history,radius=radius,q95_QMC=qs[2],q95_seed1=qs[0],q95_seed2=qs[1],q95_coarse_nodes=q_coarse,tail_above_0p006=1-np.interp(.006,A,cdf),min_ess_fraction=min(x['ess_fraction'] for x in c)))
            for filename,rows in [('calibrated_transfer.csv',sums),('calibration_nodes.csv',audit)]:
                with (out/filename).open('w') as f:
                    wr=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');wr.writeheader();wr.writerows(rows)
            print(sums[-1],flush=True)


if __name__=='__main__':
    main()
