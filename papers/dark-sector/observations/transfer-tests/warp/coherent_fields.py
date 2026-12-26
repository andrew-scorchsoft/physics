#!/usr/bin/env python3
"""Fit a projected, unknown coherent acceleration and tide to 3968 observed galaxy warps."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.optimize import minimize
from scipy.special import digamma, gammaln


SIGMA=.00125


def shape_for(name,z):
    if name=='constant':
        return np.ones(len(z))
    def rhs(n,x):
        return np.sqrt(.75*(1-1/x)/(.3+.7*np.exp(3*n)))
    sol=solve_ivp(rhs,(-np.log(4),0),[float(name)],rtol=2e-12,atol=1e-14,method='DOP853',dense_output=True)
    if not sol.success: raise RuntimeError(sol.message)
    return (sol.y[0,-1]/sol.sol(-np.log1p(z))[0])**2


def objective(d,amplitude,X,scale,prior_width,baseline):
    row=d['row']; w=d['w']; n=len(w)
    signal=amplitude*scale[row]*d['mean']; initial_var=d['error'][row]**2+(amplitude*scale[row])**2*d['variance']
    def fun(theta):
        t,l=theta[:2]; u=theta[2:]; sigma2=(SIGMA*np.exp(t))**2;nu=np.exp(l)
        residual=(w-X@u)[row]-signal; v=initial_var+sigma2; y=residual**2/(nu*v)
        ly=np.log1p(y); cl=(gammaln((nu+1)/2)-gammaln(nu/2)-.5*np.log(np.pi*nu))
        pdf=d['weight']*np.exp(-.5*(np.log(v)+(nu+1)*ly))
        dens=np.bincount(row,weights=pdf,minlength=n); resp=pdf/dens[row]
        logp=np.log(dens).sum()+n*cl+t-.5*(u@u)/prior_width**2
        score_mean=(nu+1)*residual/(nu*v+residual**2)
        gmu=np.bincount(row,weights=resp*score_mean,minlength=n)
        rr=y/(1+y)
        g_sig=1+np.sum(resp*(sigma2/v)*((nu+1)*rr-1))
        g_nu=.5*(n*(nu*(digamma((nu+1)/2)-digamma(nu/2))-1)+np.sum(resp*((nu+1)*rr-nu*ly)))
        return baseline-logp, -np.r_[g_sig,g_nu,X.T@gmu-u/prior_width**2]
    return fun


def hessian(fun,theta):
    eye=np.eye(len(theta))*1e-4
    H=np.column_stack([(fun(theta+v)[1]-fun(theta-v)[1])/(2e-4) for v in eye])
    return (H+H.T)/2


def fit(d,name,kind,nmodes,width,grid):
    z=d['redshift']; growth=shape_for(name,z); cal=np.ones(len(z)) if kind=='fid' else d['reff']
    M=d['response'][:,None]*d['basis'][:,:min(8,nmodes)]
    if nmodes>8:
        M=np.c_[M,d['transfer'][:,:nmodes-8]]
    M*=cal[:,None]*growth[:,None]
    q,r=np.linalg.qr(M,mode='reduced');X=SIGMA*q
    t=np.r_[[0.,np.log(5.6)],np.zeros(nmodes)];bounds=[(np.log(.0002/SIGMA),np.log(.003/SIGMA)),(np.log(.5),np.log(100))]+[(None,None)]*nmodes
    if nmodes and np.linalg.cond(r/np.linalg.norm(r,axis=0))>1e3: raise RuntimeError('ill-conditioned sky modes')
    lpm=[]; profile=[]; fitted0=None; h0=None; G=0.
    for i,a in enumerate(grid):
        fn=objective(d,a,X,cal*growth,width,0.)
        if i==0: G=-fn(t)[0]
        fn=objective(d,a,X,cal*growth,width,G)
        opt=minimize(fn,t,jac=True,method='L-BFGS-B',bounds=bounds,
                     options={'ftol':1e-13,'gtol':2e-6,'maxiter':900,'maxcor':18})
        if not opt.success and np.max(abs(opt.jac))>5e-4:
            raise RuntimeError(f'{a}: {opt.message}, gradient {np.max(abs(opt.jac))}')
        t=opt.x
        H=hessian(fn,t);piv=np.linalg.eigvalsh(H)
        if piv[0]<=0: raise RuntimeError('indefinite nuisance Hessian')
        # Absolute nuisance evidence constants cancel when normalising p(A).
        profile.append(-opt.fun);lpm.append(-opt.fun-.5*np.linalg.slogdet(H)[1]);
        if i==0:
            fitted0=t.copy();h0=H.copy()
            # Compare analytic score with the scalar objective after stepping off the mode.
            trial=t+.12; v=np.linspace(.15,.8,len(t));eps=1e-4
            direct=(fn(trial+eps*v)[0]-fn(trial-eps*v)[0])/(2*eps)
            if abs(direct-fn(trial)[1]@v)>1e-4:raise RuntimeError('analytic gradient cross-check failed')
    lp=np.array(lpm); lp-=lp[0]; prof=np.array(profile);prof-=prof[0]
    c=cumulative_trapezoid(np.exp(lp-lp.max()),grid,initial=0);c/=c[-1]
    q95=np.interp(.95,c,grid); c2=cumulative_trapezoid(np.exp(lp[::2]-lp.max()),grid[::2],initial=0);c2/=c2[-1]
    if nmodes:
        # Geometry coefficient units are (km/s)^2/kpc, also for tides across 200 Mpc.
        phys=np.linalg.solve(r,fitted0[2:]*SIGMA)
        s=np.diag(np.linalg.inv(h0))[2:]**.5
        pull=float(np.max(abs(fitted0[2:])/s))
    else: phys=[];pull=0.
    result=dict(history=name,radius=kind,field_modes=nmodes,nuisance_width=width,
                q95=q95,q95_coarser=np.interp(.95,c2,grid[::2]),mode=grid[np.argmax(lp)],
                tail_above_0p004=1-np.interp(.004,grid,c),max_abs_mode_pull_at_A0=pull,
                null_loglike_post_minus_prior_norm=G+profile[0],
                fitted_bulk_acceleration_norm=float(np.linalg.norm(phys[:3])))
    return result,lp,prof


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--extra',action='store_true',help='Include a second width for the bulk and tidal priors.')
    ap.add_argument('--transfer',action='store_true',help='Fit coherent modes and released force-map deformations, output to transfer_*.csv.')
    args=ap.parse_args();out=Path(__file__).resolve().parent
    with np.load(out/'coherent_input.npz') as f:d=dict(f)
    grid=np.r_[np.linspace(0,.003,101),np.linspace(.0033,.006,10),np.geomspace(.006,.02,7)[1:]]
    tests=[('constant','fid',k,100) for k in (0,3,8)]+[('constant','reff',k,100) for k in (0,8)]
    tests += [(h,kind,8,100) for h in ('1.2','1.8') for kind in ('fid','reff')]
    if args.extra: tests += [('constant',kind,8,10) for kind in ('fid','reff')]
    prefix='coherent'
    if args.transfer:
        prefix='transfer'; d['transfer']=np.load(out/'transfer_basis.npz')['columns']
        tests=[('constant','fid',k,100) for k in (12,15)]+[(h,kind,15,100) for h in ('1.2','1.8') for kind in ('fid','reff')]
        if args.extra: tests += [('constant','fid',15,10)]
    stats=[];cols={'A':grid}
    for name,kind,modes,width in tests:
        values,lp,prof=fit(d,name,kind,modes,width,grid)
        if name=='constant' and modes==0:
            expected={'fid':.0007647251314851789,'reff':.0014388317797425813}[kind]
            if abs(values['q95']/expected-1)>.01:raise RuntimeError('published null control failed')
        stats.append(values);tag=f'{name}_{kind}_{modes}_{width}'
        cols[tag+'_log_marginal']=lp;cols[tag+'_log_profile']=prof
        print(tag,values['q95'],flush=True)
        with (out/(prefix+'_results.csv')).open('w') as g:
            writer=csv.DictWriter(g,fieldnames=stats[0],lineterminator='\n');writer.writeheader();writer.writerows(stats)
        np.savetxt(out/(prefix+'_grid.csv'),np.stack(list(cols.values()),axis=1),delimiter=',',header=','.join(cols),comments='',fmt='%.10g')


if __name__=='__main__':
    main()
