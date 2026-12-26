#!/usr/bin/env python3
"""Integrate the unknown effective BCG charge for the specified central encounter."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid,trapezoid
from bullet_encounter import orbit,offset,evidence


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--draws',type=int,default=2400);ap.add_argument('--steps',type=int,default=200);args=ap.parse_args();out=Path(__file__).resolve().parent
    d={k:v[:args.draws] for k,v in dict(np.load(out/'merger_draws.npz')).items()};rows=[];summary=[]
    q=np.linspace(0,1,21)
    for name in ('1.2','1.8'):
        prep=orbit(d,name,2600,0,1.,args.steps); all_ratios=[]
        for v in q:
            pred=offset(d,prep,1.,v);par=np.sum(pred*prep[1],axis=1);vals=[np.exp(evidence(d,pred,s)[0]) for s in (1,3,10)]; all_ratios.append(vals)
            rows.append(dict(history=name,charge=v,para_median=np.median(par),para_p16=np.quantile(par,.16),para_p84=np.quantile(par,.84),ratio_1kpc=vals[0],ratio_3kpc=vals[1],ratio_10kpc=vals[2]))
        for s,y in zip((1,3,10),np.array(all_ratios).T):
            c=cumulative_trapezoid(y,q,initial=0);c/=c[-1];summary.append(dict(history=name,scatter_kpc=s,mean_ratio_uniform_q=trapezoid(y,x=q),mean_ratio_double_step=trapezoid(y[::2],x=q[::2]),q05=np.interp(.05,c,q),q50=np.interp(.50,c,q),q95=np.interp(.95,c,q),n=len(pred)))
        print(name,summary[-2],flush=True)
    for stem,rr in [('charge_grid',rows),('charge_summary',summary)]:
        with (out/(stem+'.csv')).open('w') as f:
            w=csv.DictWriter(f,fieldnames=rr[0],lineterminator='\n');w.writeheader();w.writerows(rr)


if __name__=='__main__':main()
