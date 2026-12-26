"""Public FIRAS 43-channel residual, linear distortions and optical nuisance fit.
Fit the observed residual intensity. Do not fit the archive's reconstructed
blackbody column as though it were a separately observed temperature.
"""
import json
from pathlib import Path
import numpy as np
from scipy.constants import h,k,c
from scipy.linalg import toeplitz,solve_triangular

ROOT=Path(__file__).resolve().parent
Q=[1,.176,-.203,.145,.077,-.005,-.022,.032,.053,.025,-.003,.007,.029,.029,.003,-.002,
   .016,.020,.011,.002,.007,.011,.009,.003,-.004,-.001,.003,.003,-.001,-.003,0,.003,
   .009,.015,.008,.003,-.002,0,-.006,-.006,0,.002,.008] # Fixsen et al. 1996, section 3.3

def analyse():
    wn,_,res,err,gal=np.loadtxt(ROOT/'monopole.txt',unpack=True)
    assert len(res)==len(Q)==43
    cov=toeplitz(Q)*np.outer(err,err)
    chol=np.linalg.cholesky(cov)
    nu=wn*100*c
    temp=2.725
    x=h*nu/(k*temp)
    d_logT=2*h*nu**3/(c*c)*1e23*x*np.exp(x)/np.expm1(x)**2
    # Column scales correspond to 1 microkelvin, one Galactic amplitude,
    # and 10^-6 units of each signed dimensionless distortion coefficient.
    templates={'dT_uK':d_logT*(1e-6/temp),'galaxy':gal,
               'mu_times_1e6':-d_logT/x*1e-6,'y_times_1e6':d_logT*(x/np.tanh(x/2)-4)*1e-6}
    fits={}
    for extras in [[],['mu_times_1e6'],['y_times_1e6'],['mu_times_1e6','y_times_1e6']]:
        names=['dT_uK','galaxy']+extras
        X=solve_triangular(chol,np.column_stack([templates[n] for n in names]),lower=True)
        d=solve_triangular(chol,res,lower=True)
        beta=np.linalg.lstsq(X,d,rcond=None)[0]
        cov_params=np.linalg.inv(X.T@X)
        sigma=np.sqrt(np.diag(cov_params))
        r=d-X@beta
        fits['+'.join(extras) or 'blackbody']={'chi2':float(r@r),'dof':len(d)-len(names),
             'parameters':{name:[float(b),float(s)] for name,b,s in zip(names,beta,sigma)},
             'correlation':(cov_params/np.outer(sigma,sigma)).tolist()}
    print(json.dumps(fits,indent=2))
if __name__=='__main__':
    analyse()
