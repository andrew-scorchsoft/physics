#!/usr/bin/env python3
"""Fit independent intrinsic scatter by predicted susceptibility after discarding projected force signs."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp
from coherent_fields import shape_for


def integral(d,grid,z,cal,selection,nu,order):
    # Cache a 1D Gaussian quadrature concentrated on the noise-posterior width,
    # with a tan mapping covering the entire uniform physical sigma interval.
    slot=np.cumsum(selection)-1; entry=selection[d['row']]; row=slot[d['row'][entry]]; n=sum(selection)
    w=d['w'][selection][row];e2=d['error'][selection][row]**2;wt=d['weight'][entry];
    ms=d['mean'][entry]*(z*cal)[d['row'][entry]]; cv=d['variance'][entry]*(z*cal)[d['row'][entry]]**2
    def at(a):
        vp=e2+a*a*cv; plus=(w-a*ms)**2;minus=(w+a*ms)**2
        def ll(sig):
            v=vp+sig*sig
            # Sum two equal-probability signs separately for each galaxy.
            p=.5*wt/np.sqrt(v)*(np.exp(-.5*(nu+1)*np.log1p(plus/(nu*v)))+np.exp(-.5*(nu+1)*np.log1p(minus/(nu*v))))
            return np.log(np.bincount(row,weights=p,minlength=n)).sum()
        return ll
    ll0=at(0.);lo,hi=.0002,.01
    opt=minimize_scalar(lambda s:-ll0(s),bounds=(lo,hi),method='bounded',options={'xatol':1e-13})
    mode=opt.x;h=mode*1e-3;curv=-(ll0(mode+h)-2*ll0(mode)+ll0(mode-h))/h**2
    width=np.sqrt(1/curv);left=np.arctan((lo-mode)/width);right=np.arctan((hi-mode)/width)
    x,wtg=np.polynomial.legendre.leggauss(order)
    ang=(right+left)/2+(right-left)/2*x; sigma=mode+width*np.tan(ang)
    lwt=np.log(wtg*(right-left)*.5*width/np.cos(ang)**2)
    lp=[]
    for a in grid:
        ll=at(a);lp.append(logsumexp(np.array([ll(s) for s in sigma])+lwt))
    return np.array(lp)-lp[0],mode


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--order',type=int,default=26);args=ap.parse_args()
    root=Path(__file__).resolve().parent;d=dict(np.load(root/'coherent_input.npz'));grid=np.r_[np.linspace(0,.005,101),np.linspace(.00525,.012,28),.014,.016,.018,.02];rows=[]
    rms=np.sqrt(np.bincount(d['row'],weights=d['weight']*(d['mean']**2+d['variance'])))
    for hist in ('1.2','1.8'):
        g=shape_for(hist,d['redshift'])
        for kind in ('fid','reff'):
            cal=np.ones_like(g) if kind=='fid' else d['reff'];score=rms*cal
            bins=np.searchsorted(np.quantile(score,[.5,.9,.99]),score)
            for split in (False,True):
                nu=5.56; masks=[bins==j for j in range(4)] if split else [np.ones(len(g),bool)]
                terms=[];modes=[]
                for mask in masks:
                    lp,mode=integral(d,grid,g,cal,mask,nu,args.order);terms.append(lp);modes.append(mode)
                lp=np.sum(terms,axis=0); c=cumulative_trapezoid(np.exp(lp-lp.max()),grid,initial=0); c/=c[-1]
                r=dict(history=hist,radius=kind,intrinsic_widths=len(masks),nu=nu,quad_order=args.order,
                       q95=np.interp(.95,c,grid),mode=grid[np.argmax(lp)],peak_log_marginal_gain=lp.max()-lp[0],
                       evidence_over_A0=trapezoid(np.exp(lp-lp[0]),grid)/.02,tail_above_0p012=1-np.interp(.012,grid,c),
                       null_bin_widths='|'.join(f'{s:.7g}' for s in modes),counts='|'.join(str(m.sum()) for m in masks))
                rows.append(r); print(hist,kind,len(masks),r['q95'],flush=True)
                with (root/f'scatter_results_{args.order}.csv').open('w') as f:
                    wr=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');wr.writeheader();wr.writerows(rows)


if __name__=='__main__':
    main()
