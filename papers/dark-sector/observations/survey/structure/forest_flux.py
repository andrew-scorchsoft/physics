"""Direct independent re-evaluation of the 48-point published Boera-flux likelihood.

Reads pinned Liu et al. public data and N100 network weights. Uses NumPy forward
passes, a restricted reader for the release's numeric pickles and SciPy least squares.
Reports local profile upper bounds, not new coverage limits. Run single-threaded
for predictable performance: OPENBLAS_NUM_THREADS=1 python forest_flux.py RELEASE_ROOT.
"""
import argparse
import csv
import functools
import hashlib
import pickle
from pathlib import Path
import zipfile
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.special import expit
from scipy.spatial.distance import cdist

class State:
    pass

class NumericReader(pickle.Unpickler):
    def find_class(self, module, name):
        if name in {'MinMaxScaler','StandardScaler','GlobalTGUInterpolator','LyaCorrector','RBFInterpolator'}:
            return State
        if (module,name) in {('numpy','ndarray'),('numpy','dtype'),('numpy.core.multiarray','_reconstruct'),('numpy.core.multiarray','scalar'),('builtins','float')}:
            return super().find_class(module,name)
        raise ValueError('Unexpected object in numeric input: '+str((module,name)))

def read(p):
    with p.open('rb') as f:
        return NumericReader(f).load()

def git_blob(path):
    data=path.read_bytes()
    return hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()

class System:
    redshifts=np.array([5.,4.6,4.2])
    zstrings=['5.0','4.6','4.2']
    temperatures=np.array([9286.5,8986.5,9155.5])
    bounds=np.array([[6.,15.],[.05,4.],[-1.,1.],[.3,1.8]]*3)
    def __init__(self,root,hashes):
        for name,sha in hashes.items():
            if git_blob(root/name)!=sha:raise ValueError('Release hash differs: '+name)
        self.root=root
        self.obs=read(root/'data/lya_data.pkl')
        self.tgu=read(root/'emu/tgu_interpolator.pkl')
        self.corr=read(root/'emu/lya_corrector_with_patchy.pkl')
        self.folds={s:self.load_folds(s,d) for s,d in [('cdm',5),('res',7)]}
        self.scalers={s:read(root/f'emu/emu_N100/scaler_{s}.pkl') for s in self.folds}
        self.chol=np.array([np.linalg.cholesky(self.obs[z]['Cov']) for z in self.zstrings])
        self.obsvec=np.array([self.obs[z]['Pk'] for z in self.zstrings])
        self.mult=np.array([self.correction(z) for z in self.zstrings])
        r=self.tgu.interp
        if not (r.kernel=='cubic' and r.epsilon==1 and r.neighbors is None and np.array_equal(r.powers,np.vstack((np.zeros(4),np.eye(4))))):raise ValueError('unrecognised RBF layout')
        # Check the reimplemented interpolator at the original 300 training coordinates.
        training=self.tgu_values(r.y,scaled=True)
        expected=r.d-r.smoothing[:,None]*r._coeffs[:len(r.y)]
        assert np.max(abs(training-expected)) < 2e-5
        for z in self.zstrings:
            assert np.max(abs(self.obs[z]['Cov'] @ self.obs[z]['Cov-1']-np.eye(16)))<1e-6

    def correction(self,z):
        c=self.corr;k=c.target_k;ka,kc,aa,ac=c.siiii_dict[z]
        return c.pixel_multiplier*c.patchy_dict[z]*(1+aa*np.exp(k/ka)+ac*np.exp(k/kc)*np.cos(2271*k))

    def load_folds(self,tag,dim):
        parts=[]
        for fold in range(5):
            path=self.root/f'emu/emu_N100/model_{tag}_fold{fold}.pth'
            with zipfile.ZipFile(path) as z:
                head=path.stem
                assert z.read(head+'/byteorder')==b'little'
                shapes=[(256,dim),(256,),(256,256),(256,),(256,256),(256,),(16,256),(16,)]
                parts.append([np.frombuffer(z.read(f'{head}/data/{i}'),dtype='<f4').reshape(sh).astype(float) for i,sh in enumerate(shapes)])
        return [(np.stack([p[i].T for p in parts]),np.stack([p[i+1] for p in parts])[:,None,:]) for i in range(0,8,2)]

    def tgu_values(self,inputs,scaled=False):
        r=self.tgu.interp;s=self.tgu.scaler
        x=inputs if scaled else (inputs-s.mean_)/s.scale_
        return cdist(x,r.y)**3 @ r._coeffs[:len(r.y)] + np.column_stack((np.ones(len(x)),(x-r._shift)/r._scale)) @ r._coeffs[len(r.y):]

    def network(self,tag,x):
        s=self.scalers[tag];a=x*s.scale_+s.min_
        for j,(w,b) in enumerate(self.folds[tag]):
            a=a@w+b
            if j<3:a*=expit(a)
        return a.mean(axis=0)

    def pred(self,lm,pars):
        pars=pars.reshape((3,4))
        u=np.column_stack((self.redshifts,pars)); v=np.column_stack((self.redshifts,np.full(3,lm),np.ones(3),pars))
        return np.power(10.,self.network('cdm',u)+self.network('res',v))*self.mult

    def residual(self,pars,lm,split=False):
        tgu=self.tgu_values(np.column_stack((self.redshifts,pars.reshape(3,4)[:,:3])))
        raw=self.pred(lm,pars)-self.obsvec
        flux=np.array([solve_triangular(ch,v,lower=True) for ch,v in zip(self.chol,raw)])
        temp=(tgu[:,0]-self.temperatures)/1000.
        dt=np.maximum(abs(np.diff(tgu[:,0]))-5000.,0.)/10.
        du=np.maximum(abs(np.diff(tgu[:,2]))-5.,0.)*np.sqrt(1e5)
        return (flux,temp,dt,du) if split else np.r_[flux.ravel(),temp,dt,du]

def main():
    import json
    arg=argparse.ArgumentParser();arg.add_argument('root',type=Path);arg.add_argument('--hashes',type=Path,default=Path(__file__).with_name('release-hashes.json'));arg.add_argument('--output',default='measured_flux_profile.csv');arg.add_argument('--starts',type=int,default=2)
    a=arg.parse_args();sys=System(a.root,json.loads(a.hashes.read_text()))
    rng=np.random.default_rng(20261205);ini=np.tile([9.,1.,0.,1.],3)
    from threadpoolctl import threadpool_limits
    prev=ini.copy()
    with threadpool_limits(1), open(a.output,'w',buffering=1) as file:
        w=csv.writer(file);w.writerow(['log10_mass_eV','total_chi2','flux_chi2','thermal_prior_chi2','continuity_penalty','nuisance_parameters'])
        for lm in (-19.5128205128,-19.,-19.5228787453,-20.,-20.9404,-21.,-22.):
            starts=[prev,ini]+[sys.bounds[:,0]+rng.uniform(0.2,0.8,size=12)*(sys.bounds[:,1]-sys.bounds[:,0]) for _ in range(a.starts-2)]
            fits=[least_squares(sys.residual,s,args=(lm,),bounds=sys.bounds.T,max_nfev=240,ftol=1e-9,xtol=2e-8) for s in starts]
            best=min(fits,key=lambda f: f.cost);prev=best.x
            flux,t,dt,du=sys.residual(prev,lm,split=True);chi2=2*best.cost
            w.writerow([lm,chi2,np.sum(flux**2),t@t,dt@dt+du@du,' '.join(str(v) for v in prev)]);print(f'{lm:.5f}: {chi2:.5f}',flush=True)
if __name__=='__main__':main()
