#!/usr/bin/env python3
"""Profile Planck primary CMB data by recomputing the complete CLASS spectrum at every accepted point."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.optimize import minimize
from cmb_likelihood import Planck


NAMES=('H0','omega_b','omega_c_ref','ln_1e10_As','n_s','tau','A_planck')
SEED=np.array([67.4,.049*.674**2,(.265/.999)*.674**2,np.log(21),.965,.0544,1.])
STEPS=np.array([.65,.00016,.0013,.018,.005,.007,.0025])
BOUNDS=np.array([[55,80],[.018,.026],[.095,.15],[2.85,3.3],[.89,1.05],[.018,.12],[.975,1.025]])


class Solver:
    def __init__(self,binary,source,cache,precision='',parameters=None,lmax=2600):
        self.binary=Path(binary).resolve();self.source=Path(source).resolve();self.cache=Path(cache).resolve();self.cache.mkdir(exist_ok=True,parents=True)
        self.sha=hashlib.sha256(self.binary.read_bytes()).hexdigest();self.precision=precision;self.parameters=parameters or {};self.lmax=lmax

    def ini(self,p,root):
        h,b,c,la,ns,tau=p[:6]
        return '\n'.join([f'h = {h/100:.13g}',f'omega_b = {b:.13g}',f'omega_cdm = {c:.13g}',
            'T_cmb = 2.7255','N_ur = 3.035','YHe = 0.2454',f'A_s = {np.exp(la)*1e-10:.13g}',
            f'n_s = {ns:.13g}','k_pivot = 0.05',f'tau_reio = {tau:.13g}','gauge = newtonian',
            'output = tCl,pCl,lCl','lensing = yes',f'l_max_scalars = {self.lmax}','format = class','write parameters = no',
            'headers = yes','overwrite_root = yes','root = '+str(root),self.precision,''])

    def run(self,p,model):
        key=hashlib.sha256((self.sha+str(model)+self.ini(p,'ROOT')+json.dumps(self.parameters,sort_keys=True)).encode()).hexdigest()
        file=self.cache/(key+'.npz')
        if file.exists():
            with np.load(file) as f:return f['raw']
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); ini=root/'model.ini';ini.write_text(self.ini(p,root/'out_'))
            env=dict(os.environ,OMP_NUM_THREADS='1',WARD_MODEL=model,WARD_F0='.999',WARD_X0='64');env.update(self.parameters)
            rr=subprocess.run([str(self.binary),str(ini)],cwd=self.source,env=env,capture_output=True,text=True)
            files=list(root.glob('*cl_lensed.dat'))
            if rr.returncode or len(files)!=1:raise RuntimeError('CLASS failed: '+(rr.stdout+rr.stderr)[-1900:])
            raw=np.loadtxt(files[0]);tmp=self.cache/(key+'-'+root.name+'.npz');np.savez_compressed(tmp,raw=raw);tmp.replace(file);return raw


def spectrum(raw):return raw[:,[1,3,2]]*(2.7255e6)**2


def solve(like,solver,model,start,out,workers,iterations,fixed=False):
    native=lambda p: like.compress(spectrum(solver.run(p,model)))
    c0=SEED.copy();u=(start-c0)/STEPS;trace=[];previous=None
    # At each accepted point recompute the model, build finite-difference spectral responses,
    # minimise their likelihood locally, and check the proposed point against the actual solver.
    for j in range(iterations):
        current=c0+STEPS*u;v=native(current);h=[.65,.48,.36,.28,.22][min(j,4)];ind=np.arange(3,6) if fixed else np.arange(6);d=np.eye(7)[ind]*h
        params=[c0+STEPS*(u+sign*di) for di in d for sign in (-1,1)]
        with ThreadPoolExecutor(max_workers=workers) as pool: y=list(pool.map(native,params))
        J=np.zeros((len(v),6)); J[:,ind]=np.column_stack([(y[i+1]-y[i])/(2*h) for i in range(0,len(y),2)])
        def cost(o):return like.costs(v+J@o[:6],current[6]+STEPS[6]*o[6],continuous=True).sum()
        rad=4 if j==0 else 2 if j==1 else .85
        lo=np.maximum((BOUNDS[:,0]-current)/STEPS,-rad);hi=np.minimum((BOUNDS[:,1]-current)/STEPS,rad)
        if fixed:lo[:3]=0;hi[:3]=0
        rr=minimize(cost,np.zeros(7),method='L-BFGS-B',bounds=list(zip(lo,hi)),options={'ftol':2e-14,'gtol':2e-6,'maxiter':240,'maxls':45,'eps':1e-5})
        step=rr.x.copy();old=cost(np.zeros(7));
        for backtrack in range(6):
            prop=current+STEPS*step; vp=native(prop);new=like.costs(vp,prop[6],continuous=True).sum()
            if new<=old+1e-5:break
            step*=.5
        else:step*=0;prop=current;vp=v;new=old
        u+=step;tr=dict(iteration=j,chi2_before=float(old),chi2_local_prediction=float(cost(step)),chi2_full_after=float(new),max_step=float(max(abs(step))),pars=dict(zip(NAMES,prop.tolist())))
        trace.append(tr);print(model,j,round(old,5),round(new,5),np.round(step,3).tolist(),flush=True)
        previous=J
        (out/(model+'_trace.json')).write_text(json.dumps(trace,indent=2)+'\n')
        if j>=1 and max(abs(step))<.035 and abs(old-new)<.012:break
    p=c0+STEPS*u;raw=solver.run(p,model);v=like.compress(spectrum(raw));seedv=native(SEED)
    hk=like.costs(v,p[6]);hks=like.costs(seedv,SEED[6]);
    result=dict(model=model,fit_scope="fixed background" if fixed else "background refitted",solver_sha256=solver.sha,parameters=dict(zip(NAMES,p.tolist())),seed=dict(zip(NAMES,SEED.tolist())),
        contributions=[getattr(like,'high_label','Plik-lite TTTEEE'),'Commander TT','SimAll EE','calibration prior'],seed_chi2=hks.tolist(),best_chi2=hk.tolist(),
        seed_total=float(sum(hks)),best_total=float(sum(hk)),best_total_smooth=float(sum(like.costs(v,p[6],continuous=True))),
        channel_chi2_marginal_cov=like.channel_chi2(v,p[6]),published_control_loglike=like.test_loglike,trace=trace)
    (out/(model+'_fit.json')).write_text(json.dumps(result,indent=2)+'\n');(out/(model+'_best.ini')).write_text(solver.ini(p,model+'_best_'))
    np.savez_compressed(out/(model+'_fit_spectra.npz'),raw=raw,seed_raw=solver.run(SEED,model),compressed=v,seed_compressed=seedv,derivative=previous,scales=STEPS)
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('model',choices=['weak','reference']);ap.add_argument('--binary',type=Path,required=True);ap.add_argument('--class-source',type=Path,required=True)
    ap.add_argument('--cache',type=Path,required=True);ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parent);ap.add_argument('--workers',type=int,default=3);ap.add_argument('--iterations',type=int,default=4);ap.add_argument('--start',type=Path)
    ap.add_argument('--fixed-background',action='store_true');args=ap.parse_args();args.out.mkdir(exist_ok=True,parents=True);start=SEED.copy()
    if args.start:
        ss=json.loads(args.start.read_text());sp=ss[-1]['pars'] if isinstance(ss,list) else ss['parameters'];start=np.array([sp[n] for n in NAMES])
    solve(Planck(),Solver(args.binary,args.class_source,args.cache),args.model,start,args.out,args.workers,args.iterations,args.fixed_background)


if __name__=='__main__':main()
