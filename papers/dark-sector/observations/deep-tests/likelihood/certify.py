#!/usr/bin/env python3
"""Re-evaluate fits at lmax=3100 and tighter numerical settings, and preserve native lensing spectra."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from cmb_likelihood import Planck
from fit_spectra import Solver,NAMES,SEED,STEPS,spectrum


TIGHT='tol_perturbations_integration = 2.e-6\nl_linstep = 20\nl_logstep = 1.09\nk_per_decade_for_pk = 30'


def partition(like,vec,cal):
    z=solve_triangular(like.L,(like.v['data']-vec[:613]/cal**2),lower=True)
    return [float(t@t) for t in (z[:215],z[215:414],z[414:])]


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--binary',type=Path,required=True);ap.add_argument('--class-source',type=Path,required=True);ap.add_argument('--cache',type=Path,required=True);ap.add_argument('--workers',type=int,default=2);args=ap.parse_args();out=Path(__file__).resolve().parent
    like=Planck();sol=Solver(args.binary,args.class_source,args.cache,precision=TIGHT,lmax=3100)
    export=out/'precision';export.mkdir(exist_ok=True)
    def do(item):
        scope,model=item;par_dir=out/'fixed' if scope=='fixed' else out
        p=SEED.copy() if scope=='seed' else np.array([json.loads((par_dir/(model+'_fit.json')).read_text())['parameters'][n] for n in NAMES]);v0=like.compress(spectrum(sol.run(p,model)));before=like.costs(v0,p[6]);step=np.zeros(7)
        if scope!='seed':
            # Correct the local optimum for the change in numerical settings using
            # derivatives recovered from the nonlinear native CLASS fit. Verify the
            # corrected point with the tighter solver rather than its Taylor spectrum.
            j=np.load(par_dir/(model+'_fit_spectra.npz'))['derivative'];bounds=[(-.6,.6)]*7
            if scope=='fixed':bounds[:3]=[(0,0)]*3
            def cost(s):return sum(like.costs(v0+j@s[:6],p[6]+s[6]*STEPS[6],continuous=True))
            r=minimize(cost,np.zeros(7),method='L-BFGS-B',bounds=bounds,options={'ftol':2e-14,'gtol':2e-6,'maxiter':180,'eps':1e-5});step=r.x
            corrected=p+step*STEPS;vv=like.compress(spectrum(sol.run(corrected,model)))
            if sum(like.costs(vv,corrected[6],continuous=True))<sum(like.costs(v0,p[6],continuous=True)):p=corrected
            else:step=np.zeros_like(step)
        raw=sol.run(p,model);vv=like.compress(spectrum(raw)); cc=like.costs(vv,p[6]);cs=like.costs(vv,p[6],continuous=True)
        np.save(export/(scope+'_'+model+'_projected.npy'),vv)
        if scope!='seed':
            tag=scope+'_'+model;np.savetxt(export/(tag+'_native.dat'),raw,fmt='%.11e',header='CLASS native dimensionless D_l, columns ell TT EE TE BB phiphi Tphi Ephi; see CLASS output convention')
            (export/(tag+'.ini')).write_text(sol.ini(p,tag+'_'))
        return dict(scope=scope,model=model,parameters=dict(zip(NAMES,p.tolist())),contributions=cc.tolist(),total=float(sum(cc)),total_interpolated_SimAll=float(sum(cs)),
              initial_precision_contributions=before.tolist(),max_tangent_shift=float(np.max(abs(step))),high_l_conditional_chi2=partition(like,vv,p[6]),channel_standalone_chi2=like.channel_chi2(vv,p[6]))
    cases=[(s,m) for s in ('seed','full','fixed') for m in ('reference','weak')]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results=[]
        for d in pool.map(do,cases):
            results.append(d);print(d['scope'],d['model'],d['total'],flush=True);(export/'results.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':main()
