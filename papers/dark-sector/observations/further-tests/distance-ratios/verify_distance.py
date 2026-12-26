"""Independent integrations and least-squares checks at the two tested deformations."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from test_distance import Distances

for high in [True, False]:
    data=Distances(high)
    for gamma in [0., .2]:
        def residual(par):
            omega,scale=par
            z_eval,ix=np.unique(data.z,return_inverse=True)
            def deriv(z,r):
                return [1/np.sqrt(omega*(1+z)**3+1-omega)]
            sol=solve_ivp(deriv,(0,z_eval[-1]),[0],t_eval=z_eval,rtol=1e-11,atol=1e-13,method='DOP853')
            r=sol.y[0][ix]
            s=1+gamma*r
            transverse=r/s
            radial=1/(np.sqrt(omega*(1+data.z)**3+1-omega)*s**2)
            assert np.allclose(transverse/radial,s*r*np.sqrt(omega*(1+data.z)**3+1-omega))
            volume=np.cbrt(data.z*radial*transverse**2)
            v=np.select([data.kind=='DM_over_rs',data.kind=='DH_over_rs'],[transverse,radial],default=volume)
            return solve_triangular(data.chol,data.data-scale*v,lower=True)
        fit=least_squares(residual,[.22,28],bounds=([.05,1],[.8,100]),
                          ftol=1e-13,gtol=1e-13,xtol=1e-13)
        diff=abs(2*fit.cost-data.profile(gamma)[0]);assert diff<1e-7
        print(high,gamma,diff)
