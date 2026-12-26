#!/usr/bin/env python3
"""Refit the 3968-galaxy warp measurements with a redshift-dependent static template.

Run from this directory with Python 3.9+, NumPy and SciPy. The nuisance integral
uses Gauss-Hermite quadrature, independently of the published Laplace code.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp, trapezoid
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp


BASE_SIGMA=0.00125
BOUNDS=[(np.log(.0002/BASE_SIGMA),np.log(.003/BASE_SIGMA)),(np.log(.5),np.log(100.))]


def coupling(xi,z):
    def dy(n,x):
        a3=np.exp(3*n)
        return np.sqrt(.75*(1-1/x)/(.30+.70*a3))
    sol=solve_ivp(dy,(np.log(.25),0),[xi],dense_output=True,method='DOP853',rtol=1e-12,atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    return 2/sol.y[0,-1]**2,2/sol.sol(-np.log1p(z))[0]**2


def loglike_at_signal(data,amp):
    row=data['row']; weight=data['weight']; n=len(data['w'])
    r2=(data['w'][row]-amp[row]*data['mean'])**2
    var0=data['error'][row]**2+amp[row]**2*data['variance']
    def loglike(theta):
        log_sigma,lnu=theta
        nu=np.exp(lnu)
        var=var0+(BASE_SIGMA*np.exp(log_sigma))**2
        density=weight*np.exp(-.5*(np.log(var)+(nu+1)*np.log1p(r2/(nu*var))))
        by_gal=np.bincount(row,weights=density,minlength=n)
        return np.log(by_gal).sum()+n*(gammaln((nu+1)/2)-gammaln(nu/2)-.5*np.log(np.pi*nu))
    return loglike


def rule(data,order):
    """A fixed quadrature centre/shape near the null; include the d(sigma) Jacobian."""
    null=loglike_at_signal(data,np.zeros(len(data['w'])))
    def loss(theta):
        return -null(theta)-theta[0]
    opt=minimize(loss,[.0,np.log(5.)],bounds=BOUNDS,method='Nelder-Mead',
                 options={'xatol':1e-9,'fatol':1e-10,'maxiter':1200})
    if not opt.success:
        raise RuntimeError(opt.message)
    t=opt.x; step=.0004; I=np.eye(2)*step
    H=np.array([[(loss(t+i+j)-loss(t+i-j)-loss(t-i+j)+loss(t-i-j))/(4*step**2)
                 for i in I] for j in I])
    L=np.linalg.cholesky(np.linalg.inv(H))
    nodes,weights=np.polynomial.hermite.hermgauss(order)
    points=[]; coefficients=[]
    for i,xi in enumerate(nodes):
        for j,xj in enumerate(nodes):
            p=t+np.sqrt(2)*L@np.array([xi,xj]);
            if any(not (lo<a<hi) for a,(lo,hi) in zip(p,BOUNDS)):
                continue
            points.append(p)
            coefficients.append(np.log(weights[i]*weights[j])+xi**2+xj**2+p[0])
    return np.array(points),np.array(coefficients)


def posterior(data,shape,grid,quad):
    nodes,coeff=quad
    lp=[]
    for amplitude in grid:
        fn=loglike_at_signal(data,amplitude*shape)
        lp.append(logsumexp(np.array([fn(p) for p in nodes])+coeff))
    return np.array(lp)-lp[0]


def summarise(grid,lp):
    p=np.exp(lp-lp.max()); integral=cumulative_trapezoid(p,grid,initial=0.)
    cdf=integral/integral[-1]
    qs=np.interp([.5,.68,.95],cdf,grid)
    return qs,np.interp(.003,grid,1-cdf),grid[np.argmax(lp)]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--dir',type=Path,default=Path(__file__).resolve().parent)
    ap.add_argument('--order',type=int,default=5)
    ap.add_argument('--check',action='store_true',help='Also run order 3 on the same amplitude grid.')
    args=ap.parse_args(); out=args.dir
    with np.load(out/'warp_measurements.npz') as arrays:
        data={k:arrays[k] for k in arrays.files}
    ref=json.loads((out/'warp_reference.json').read_text())
    n=len(data['w']); z=data['redshift']; ones=np.ones(n)
    # Flat prior on present effective strength in [0,.02]. Concentrate resolution near zero.
    grid=np.r_[np.linspace(0,.003,151),np.linspace(.003,.006,31)[1:],np.geomspace(.006,.02,18)[1:]]
    order=args.order; quad=rule(data,order); check=rule(data,3) if args.check else None
    samples={}; stats=[]
    for history in ('constant','xi1.2','xi1.8'):
        a0,az=(1.,ones) if history=='constant' else coupling(float(history[2:]),z)
        for variant,scale in [('fiducial',ones),('reff',data['reff'])]:
            shape=az/a0*scale
            lp=posterior(data,shape,grid,quad); label=f'{history}_{variant}'; samples[label]=lp
            qs,tail,mode=summarise(grid,lp)
            coarse=np.r_[np.arange(0,151,2),np.arange(152,len(grid),2),len(grid)-1]
            q_grid=summarise(grid[coarse],lp[coarse])[0][2]
            q_rule=summarise(grid,posterior(data,shape,grid,check))[0][2] if check else np.nan
            q_release=ref['8Mpc_'+variant]['q95'] if history=='constant' else np.nan
            evidence_ratio=trapezoid(np.exp(lp),grid)/trapezoid(np.exp(samples['constant_'+variant]),grid)
            result=dict(history=history,calibration=variant,evidence_ratio_to_constant=evidence_ratio,alpha0=a0 if history!='constant' else np.nan,
                        min_alpha_over_alpha0=min(az/a0),max_alpha_over_alpha0=max(az/a0),
                        q50=qs[0],q68=qs[1],q95=qs[2],posterior_mode=mode,
                        fraction95=qs[2]/a0 if history!='constant' else np.nan,
                        tail_above_0p003=tail,q95_double_step=q_grid,q95_order3=q_rule,published_constant_q95=q_release)
            if np.isfinite(q_release) and abs(qs[2]/q_release-1)>.02:
                raise RuntimeError(f'failed to reproduce {variant} control: {qs[2]} vs {q_release}')
            print(history,variant,qs,mode,q_rule,flush=True)
            stats.append(result)
    with (out/'warp_refit.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=stats[0],lineterminator='\n');wr.writeheader();wr.writerows(stats)
    np.savetxt(out/'warp_likelihood.csv',np.column_stack([grid]+list(samples.values())),delimiter=',',
               header='effective_strength_today,'+','.join(samples),comments='',fmt='%.10g')


if __name__=='__main__':
    main()
