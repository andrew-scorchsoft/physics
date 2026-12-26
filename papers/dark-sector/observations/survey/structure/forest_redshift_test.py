"""Test if released forest data require differing constant-history template labels across z.
The label at a redshift encodes the whole fiducial model history and is not an
instantaneous mass measurement. The common vs split result is descriptive fit quality.
Run after forest_flux.py. Arguments: release root, measured_flux_profile.csv, output.csv.
"""
import sys,csv,json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from threadpoolctl import threadpool_limits
from forest_flux import System

root,profile_file,out=map(Path,sys.argv[1:]);sy=System(root,json.loads(Path(__file__).with_name('release-hashes.json').read_text()));rng=np.random.default_rng(314159)
with profile_file.open() as fp: pars=np.array([np.fromstring(r['nuisance_parameters'],sep=' ') for r in csv.DictReader(fp)])
with threadpool_limits(1), out.open('w',buffering=1) as outp:
 w=csv.writer(outp);w.writerow(['case','start','log_m5.0','log_m4.6','log_m4.2','total_chi2','z5.0_flux_chi2','z4.6_flux_chi2','z4.2_flux_chi2','thermal_chi2','continuity_penalty']); best_params=None
 for case,nm in [('common',1),('split',3)]:
  def fun(u): return sy.residual(u[nm:],u[:nm] if nm>1 else u[0]);
  bounds=np.vstack((np.tile([-23.,-19.],(nm,1)),sy.bounds)).T
  for i in range(9):
   p=pars[i%len(pars)];lm=rng.uniform(-21,-19,size=nm)
   if i==0 and best_params is not None:lm=np.full(nm,best_params[0]);p=best_params[1:]
   fit=least_squares(fun,np.r_[lm,p],bounds=bounds,ftol=5e-10,xtol=3e-8,max_nfev=300)
   raw=fit.x; lms=np.broadcast_to(raw[:nm],(3,)); flux,t,dt,du=sy.residual(raw[nm:],lms,split=True); val=np.sum(flux**2)+t@t+dt@dt+du@du
   if case=='common' and (best_params is None or val<best):best_params=raw;best=val
   w.writerow([case,i,*lms,val,*np.sum(flux**2,axis=1),t@t,dt@dt+du@du]);print(case,i,round(val,5),np.round(lms,3),flush=True)
