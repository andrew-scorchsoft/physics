#!/usr/bin/env python3
"""Check the amplitude-dependent Laplace correction by scrambled quasi-Monte Carlo importance sampling."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp, ndtri
from scipy.stats import chi2,qmc
from coherent_fields import SIGMA, hessian, objective, shape_for


def corrections(d,name,radius,nmodes,amplitudes,power=10):
    sh=shape_for(name,d['redshift']);scale=np.ones_like(sh) if radius=='fid' else d['reff']; amp_scale=sh*scale
    full=d['response'][:,None]*d['basis'];M=np.c_[full,d['transfer'][:,:max(0,nmodes-8)]] if nmodes>8 else full[:,:nmodes]
    Q,R=np.linalg.qr(M*amp_scale[:,None],mode='reduced'); X=SIGMA*Q
    t=np.r_[0.,np.log(5.6),np.zeros(nmodes)]; dim=len(t); rec=[];nu_prop=6
    bounds=[(np.log(.0002/SIGMA),np.log(.003/SIGMA)),(np.log(.5),np.log(100))]+[(None,None)]*nmodes
    # Two high-leverage objects carry most of the non-Gaussianity of the transfer columns.
    # A proposal centred on the nuisance posterior with these galaxies removed covers
    # secondary mixture peaks without discarding either measurement from the integral.
    remove=np.argsort(-np.sum(Q**2,axis=1))[:2]; retained=np.ones(len(d['w']),bool);retained[remove]=False
    rows=retained[d['row']]; relabel=np.cumsum(retained)-1
    small=dict(d,w=d['w'][retained],error=d['error'][retained],row=relabel[d['row'][rows]],
               weight=d['weight'][rows],mean=d['mean'][rows],variance=d['variance'][rows])
    for amplitude in amplitudes:
        fn=objective(d,amplitude,X,amp_scale,100.,20120.)
        opt=minimize(fn,t,jac=True,method='L-BFGS-B',bounds=bounds,options={'ftol':1e-13,'gtol':1e-6,'maxcor':20}); t=opt.x
        H=hessian(fn,t); L=np.linalg.cholesky(np.linalg.inv(H))
        fn_s=objective(small,amplitude,X[retained],amp_scale[retained],100.,20120.)
        opts=minimize(fn_s,t,jac=True,method='L-BFGS-B',bounds=bounds,options={'ftol':1e-13,'gtol':1e-6,'maxcor':20})
        ts=opts.x; Hs=hessian(fn_s,ts); Ls=np.linalg.cholesky(np.linalg.inv(Hs))
        # Independent deterministic likelihood evaluation; no analytic scores are needed in the sampler.
        row=d['row'];n=len(d['w']); a=amplitude*amp_scale[row]; mean=a*d['mean']; var0=a*a*d['variance']+d['error'][row]**2
        def logprob(theta):
            ls,lnu=theta[:2];u=theta[2:];nu=np.exp(lnu)
            if not(bounds[0][0]<ls<bounds[0][1] and bounds[1][0]<lnu<bounds[1][1]):return -np.inf
            delta=(d['w']-X@u)[row]-mean; v=var0+(SIGMA*np.exp(ls))**2
            weight=d['weight']*np.exp(-.5*(np.log(v)+(nu+1)*np.log1p(delta**2/(nu*v))))
            return (np.log(np.bincount(row,weights=weight,minlength=n)).sum()
                     +n*(gammaln((nu+1)/2)-gammaln(nu/2)-.5*np.log(np.pi*nu))+ls-u@u/20000.)
        peak=logprob(t)
        for seed in (84523,14629):
            U=qmc.Sobol(dim+2,scramble=True,seed=seed).random_base2(power)
            z=ndtri(U[:,:dim]); scale_t=np.sqrt(nu_prop/chi2.ppf(U[:,-2],nu_prop));component=U[:,-1]
            theta=t+z@L.T
            wide=(component>=.35); z[component>=.90]*=scale_t[component>=.90,None]
            theta[wide]=ts+z[wide]@Ls.T
            full_z=theta-t; part_z=theta-ts
            r0=np.sum((full_z@H)*full_z,axis=1); r1=np.sum((part_z@Hs)*part_z,axis=1)
            ldet=.5*np.linalg.slogdet(H)[1]; ldet1=.5*np.linalg.slogdet(Hs)[1]
            norm0=ldet-.5*(dim*np.log(2*np.pi)+r0);norm1=ldet1-.5*(dim*np.log(2*np.pi)+r1)
            stud=ldet1+gammaln((nu_prop+dim)/2)-gammaln(nu_prop/2)-.5*dim*np.log(np.pi*nu_prop)-.5*(nu_prop+dim)*np.log1p(r1/nu_prop)
            density=logsumexp(np.stack([np.log(.35)+norm0,np.log(.55)+norm1,np.log(.10)+stud]),axis=0)
            lw=np.array([logprob(y) for y in theta])-peak-density-.5*dim*np.log(2*np.pi)+ldet
            c=logsumexp(lw)-np.log(len(z)); ess=np.exp(2*logsumexp(lw)-logsumexp(2*lw))/len(z)
            rec.append(dict(history=name,radius=radius,modes=nmodes,A=amplitude,seed=seed,draws=len(z),log_laplace_correction=c,ess_fraction=ess))
    return rec


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--power',type=int,default=10);args=ap.parse_args()
    out=Path(__file__).resolve().parent; d=dict(np.load(out/'coherent_input.npz'));d['transfer']=np.load(out/'transfer_basis.npz')['columns']; rows=[]
    for n in (8,15):
        for kind in (('fid',) if n==8 else ('fid','reff')):
            for row in corrections(d,'1.2',kind,n,[0,.0006,.0012,.0024],args.power):
                rows.append(row)
            print(n,kind,[(round(r['log_laplace_correction'],3),round(r['ess_fraction'],2)) for r in rows[-8:]],flush=True)
            with (out/'integration_check.csv').open('w') as f:
                w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)


if __name__=='__main__':
    main()
