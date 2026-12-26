#!/usr/bin/env python3
"""Profile the primary CMB, lens reconstruction and BAO covariance blocks together."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_triangular
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
for module in ('likelihood', 'lensing', 'bao'):
    sys.path.insert(0, str(HERE.parent / module))
from cmb_likelihood import Planck
from fit_spectra import BOUNDS, NAMES, STEPS, Solver, spectrum
from certify import TIGHT
from score_act import INDEX, TYPES, calc, from_class
from score_bao import SHA

# CLASS 3.3.4 at Tcmb=2.7255 K, N_ur=3.035, with all neutrinos massless.
# Verified by reading the background table from the native executable.
OMEGA_R_H2 = 9.196020620432e-5 * .674**2
BLOCKS = ('Plik-lite', 'Commander', 'SimAll', 'Planck calibration', 'ACT DR6 lensing', 'DESI DR2 BAO')


def act_theory(raw):
    ell = raw[:2998, 0]
    if not np.array_equal(ell, np.arange(2, 3000)):
        raise ValueError('Require native lensed spectra through ell=2999')
    prefactor = ell * (ell + 1)
    theory = {key: np.r_[0., 0., raw[:2998, i] * (2*np.pi*(2.7255e6)**2) / prefactor] for key, i in INDEX.items()}
    theory['kk'] = np.r_[0., 0., raw[:2998, 5] * np.pi*prefactor/2]
    return theory


class JointData:
    def __init__(self, args):
        self.primary = Planck(args.planck)
        self.act = dict(np.load(args.act))
        self.offset = self.ratio = self.primary_offset = None
        if args.transfer:
            linear, nonlinear = map(from_class, args.transfer)
            self.ratio = np.ones(3000)
            self.ratio[2:] = nonlinear['kk'][2:] / linear['kk'][2:]
            self.offset = {k: nonlinear[k]-linear[k] for k in TYPES}
            if args.transfer_primary:
                raw_lin,raw_nl = (np.loadtxt(path) for path in args.transfer)
                self.primary_offset = self.primary.compress(spectrum(raw_nl)-spectrum(raw_lin))
        for name, digest in SHA.items():
            f = args.bao / (name + '.txt')
            if hashlib.sha256(f.read_bytes()).hexdigest() != digest:
                raise ValueError(f'Unexpected DESI {name} file')
        targets = np.loadtxt(args.bao / 'mean.txt', dtype=str, skiprows=1)
        self.z = targets[:, 0].astype(float)
        self.kind = targets[:, 2]
        self.bao_y = targets[:, 1].astype(float)
        self.bao_L = np.linalg.cholesky(np.loadtxt(args.bao / 'cov.txt'))
        self.act_L = np.linalg.cholesky(self.act['cov'])
        self.hartlap = (796-10-2)/(796-1)

    def distances(self, p, rd):
        h = p[0] / 100
        om = (p[1]+p[2]) / h**2
        rad = OMEGA_R_H2 / h**2
        def inv_e(z):
            return (om*(1+z)**3 + rad*(1+z)**4 + 1-om-rad)**(-.5)
        dh = 299792.458/p[0] * inv_e(self.z)
        dm = 299792.458/p[0] * np.array([quad(inv_e, 0, z, epsabs=1.e-11)[0] for z in self.z])
        dv = (dm**2*self.z*dh)**(1/3)
        return np.select([self.kind=='DM_over_rs',self.kind=='DH_over_rs',self.kind=='DV_over_rs'],[dm,dh,dv],default=np.nan)/rd

    def project(self, p, raw, rd):
        primary = self.primary.compress(spectrum(raw))
        if self.primary_offset is not None:
            primary += self.primary_offset
        act = act_theory(raw)
        if self.offset is not None:
            act['kk'] *= self.ratio
            for k in TYPES:
                act[k] += self.offset[k]
        lens = calc(act, self.act)['cmb_corrected']['model_bandpowers']
        return np.r_[primary, lens, self.distances(p, rd)]

    def costs(self, vec, cal, smooth):
        a = solve_triangular(self.act_L, self.act['y'] - vec[669:679], lower=True)
        b = solve_triangular(self.bao_L, self.bao_y - vec[679:], lower=True)
        return np.r_[self.primary.costs(vec[:669], cal, continuous=smooth), self.hartlap*(a@a), b@b]


class Native(Solver):
    def run_native(self, p, model):
        ini_text = self.ini(p,'ROOT') + 'thermodynamics_verbose = 1\n'
        key = hashlib.sha256((self.sha + model + ini_text).encode()).hexdigest()
        cache = self.cache / (key + '.npz')
        if cache.exists():
            with np.load(cache) as data:
                return data['raw'], float(data['rs_drag_Mpc'])
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            ini = root / 'model.ini'
            ini.write_text(ini_text.replace('root = ROOT','root = ' + str(root/'run_')))
            env = {**os.environ,'OMP_NUM_THREADS':'1','WARD_MODEL':'reference' if model=='reference' else 'weak',
                   'WARD_F0':str(1/(1+(.999**-1-1)/4)) if model=='weak128' else '.999',
                   'WARD_X0':'128' if model=='weak128' else '64'}
            run = subprocess.run([str(self.binary),str(ini)],cwd=self.source,env=env,capture_output=True,text=True)
            if run.returncode:
                raise RuntimeError(run.stdout + run.stderr)
            drag = re.search(r'with comoving sound horizon rs = ([\d.]+)',run.stdout)
            if not drag:
                raise RuntimeError('Cannot read drag horizon: '+run.stdout)
            rd = float(drag.group(1))
            raw = np.loadtxt(next(root.glob('*cl_lensed.dat')))
            tmp = cache.with_suffix('.'+root.name+'.npz')
            np.savez_compressed(tmp, raw=raw, rs_drag_Mpc=rd)
            tmp.replace(cache)
        return raw, rd


def params_dict(p):
    return dict(zip(NAMES, p.tolist()))


def optimise(model, data, fast, tight, args, pool):
    out = args.out
    source = json.loads(args.start.read_text())
    p = np.array([next(r for r in source if r['model']==model and r['scope']=='full')['parameters'][n] for n in NAMES])
    trace = []
    def project(solver, pars):
        raw, rd = solver.run_native(pars, model)
        return data.project(pars, raw, rd)
    for j in range(args.iterations):
        # The last two cycles use tight spectra at their centre and accepted points.
        solver = tight if j >= args.iterations-2 else fast
        v = project(solver,p)
        old = data.costs(v,p[-1],True).sum()
        print(model,j, 'start',round(old,4),flush=True)
        h = [0.65,.45,.35,.3,.28][min(j,4)]
        dirs = np.eye(7)[:6] * h * STEPS
        # The same base finite-difference Jacobian at a fixed point is good for the
        # smooth vs floor SimAll choices and for the fast vs tight predictions.
        tasks = [p+sign*d for d in dirs for sign in (-1,1)]
        futures = [pool.submit(project, fast, par) for par in tasks]
        a = [f.result() for f in futures]
        J = np.column_stack([(a[i+1]-a[i])/(2*h) for i in range(0,12,2)])
        def local(q):
            val = data.costs(v+J@q[:6],p[-1]+STEPS[-1]*q[-1],True).sum()
            return val if np.isfinite(val) else 1e10 + float(q@q)
        rad = 4 if j==0 else 2 if j==1 else .75
        lo = np.maximum((BOUNDS[:,0]-p)/STEPS,-rad)
        hi = np.minimum((BOUNDS[:,1]-p)/STEPS,rad)
        sol = minimize(local,np.zeros(7),method='L-BFGS-B',bounds=list(zip(lo,hi)),
            options={'ftol':2.e-14,'gtol':2.e-6,'maxiter':240,'maxls':40,'eps':1.e-5})
        if not sol.success or (np.max(abs(sol.x))<1.e-6 and j==0):
            simplex = minimize(local,np.zeros(7),method='Powell',bounds=list(zip(lo,hi)),
                options={'xtol':1.e-5,'ftol':1.e-10,'maxiter':100})
            if simplex.fun<sol.fun:
                sol = simplex
        step = sol.x.copy()
        for backtrack in range(7):
            next_p = p + STEPS*step
            vv = project(solver,next_p)
            new = data.costs(vv,next_p[-1],True).sum()
            if new <= old+1.e-6:
                break
            step *= .5
        else:
            step[:] = 0
            next_p,vv,new = p,v,old
        rec = dict(pass_index=j,solver='tight' if solver is tight else 'default',before=old,
                   local_at_proposal=local(step),full_after=new,step_scaled=step.tolist(),
                   parameters=params_dict(next_p),blocks=data.costs(vv,next_p[-1],False).tolist())
        trace.append(rec);p = next_p
        (out/(model+'_trace.json')).write_text(json.dumps(trace,indent=2)+'\n')
        print(model,j,'end',round(new,4),'native blocks',np.round(rec['blocks'],3).tolist(), 'max scaled step',round(np.max(abs(step)),3),flush=True)
        if solver is tight and j>args.iterations-2 and np.max(abs(step))<.05:
            break
    raw,rd = tight.run_native(p, model)
    v = data.project(p, raw, rd)
    native = data.costs(v,p[-1],False)
    smooth = data.costs(v,p[-1],True)
    result = dict(model=model,parameters=params_dict(p),rs_drag_Mpc=rd,block_names=BLOCKS,
        chi2_by_block=native.tolist(),chi2=float(native.sum()),chi2_interpolated_SimAll=float(smooth.sum()),
        cmb_primary=float(sum(native[:4])),ACT=float(native[4]),DESI=float(native[5]),trace=trace)
    np.savetxt(out/(model+'_native.dat'),raw,fmt='%.11e',header='CLASS native dimensionless D_l, columns ell TT EE TE BB phiphi Tphi Ephi; see CLASS output convention')
    np.savez_compressed(out/(model+'_projection.npz'),compressed=v,jacobian=J)
    (out/(model+'_best.ini')).write_text(tight.ini(p,model+'_'))
    (out/(model+'_result.json')).write_text(json.dumps(result,indent=2)+'\n')
    print(model, 'DONE',native.sum(),params_dict(p),flush=True)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name, default in [('binary','boltzmann/class-ward'),('class-source','boltzmann/class_public-3.3.4'),
              ('planck','likelihood/planck2018.npz'),('act','cache/response.npz'),('bao','bao/data'),
              ('cache','joint-cache'),('start','likelihood/precision/results.json')]:
        parser.add_argument('--'+name,type=Path,default=HERE.parent/default)
    parser.add_argument('--out',type=Path,default=HERE/'linear')
    parser.add_argument('--transfer',type=Path,nargs=2,metavar=('REF_LINEAR','REF_HALOFIT'),help='fixed common lensing-response sensitivity for the ACT block')
    parser.add_argument('--models',nargs='+',choices=['reference','weak','weak128'],default=['reference','weak'])
    parser.add_argument('--transfer-primary',action='store_true',help='also transfer additive lensed primary TT, TE and EE corrections')
    parser.add_argument('--workers',type=int,default=7)
    parser.add_argument('--iterations',type=int,default=4)
    args=parser.parse_args()
    if args.iterations<2:
        parser.error('at least two iterations')
    args.out.mkdir(parents=True,exist_ok=True)
    data=JointData(args)
    fast=Native(args.binary,args.class_source,args.cache,lmax=3100)
    tight=Native(args.binary,args.class_source,args.cache,precision=TIGHT,lmax=3100)
    with ThreadPoolExecutor(max_workers=args.workers) as pool, ThreadPoolExecutor(max_workers=len(args.models)) as models:
        jobs=[models.submit(optimise,m,data,fast,tight,args,pool) for m in args.models]
        results=[j.result() for j in jobs]
    if len(results)!=2:
        return
    ref,weak=results
    delta=np.array(weak['chi2_by_block'])-ref['chi2_by_block']
    comparison=dict(block_names=BLOCKS,weak_minus_reference=delta.tolist(),total=float(delta.sum()),
                    primary=float(sum(delta[:4])),ACT=delta[4],DESI=delta[5],
                    joint_reference=ref['chi2'],joint_weak=weak['chi2'])
    (args.out/'comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
    print(json.dumps(comparison),flush=True)

if __name__=='__main__':
    main()
