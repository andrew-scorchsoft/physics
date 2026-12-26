"""Independent equation-of-motion, distance and kernel-density checks."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.stats import gaussian_kde
from lens_test import Kernel, Z, FILENAMES


def verify_field(gamma, matter=.2974618194, x0=5., baryon=.05):
    zmax = Z.max()
    def e0(z):
        return np.sqrt(matter*(1+z)**3+1-matter)
    def values(z,x):
        r = quad(lambda t:1/e0(t),0,z,epsabs=1e-12)[0]
        s = 1+gamma*r
        u = 1+z
        hubble = e0(z)*s**2
        dh = 1.5*matter*u**2/e0(z)*s**2+2*gamma*s
        cold = (baryon+(matter-baryon)*x0/x)*u**3
        velocity = np.sqrt(2*u*hubble*dh-3*cold)
        potential = hubble**2-velocity**2/6-cold
        return hubble, velocity, potential
    def rhs(z,state):
        h,v,_ = values(z,float(state[0]))
        return [v/((1+z)*h)]
    sol = solve_ivp(rhs,[0,zmax],[x0],rtol=2e-12,atol=1e-13,method='DOP853',dense_output=True)
    assert sol.success
    z = np.linspace(0,zmax,801)
    x=sol.sol(z)[0]
    h,velocity,pot=np.array([values(t,a) for t,a in zip(z,x)]).T
    def derivative(y):
        return (y[:-4]-8*y[1:-3]+8*y[3:-1]-y[4:])/(12*(z[1]-z[0]))
    mid=slice(2,-2)
    us=1+z[mid]
    iner=us*h[mid]*derivative(velocity)
    friction=-3*h[mid]*velocity[mid]
    gradient=3*derivative(pot)/derivative(x)
    force=-3*(matter-baryon)*us**3*x0/x[mid]**2
    terms=np.stack([iner,friction,gradient,force])
    kg=np.max(abs(terms.sum(axis=0))/np.abs(terms).sum(axis=0))
    h0ev=73*1000/3.085677581491367e22*6.582119569e-16
    mev=1e-22*x0/x
    return dict(gamma=gamma,X0=x0,max_fractional_scalar_eom_residual=float(kg),
                mass_ratio_zmax=float(x0/x[-1]), q0=-1+1.5*matter+2*gamma,
                max_H_over_mass_example=float(np.max(h*h0ev/mev)),
                max_abs_dotmass_over_mass_squared_example=float(np.max(velocity/x*h0ev/mev)))


def validate_kde(root):
    cases=[('J1206',True),('WFI2033',False)]
    errors={}
    for name,ispair in cases:
        samples=np.loadtxt(root/'h0licow_distance_chains'/FILENAMES[name],skiprows=1,delimiter=',').T
        weights=None if ispair else samples[1]
        data=samples if ispair else samples[:1]
        own=Kernel(data,weights)
        theirs=gaussian_kde(data,weights=weights)
        at=np.array([np.quantile(data,q,axis=1) for q in [.35,.5,.65]]).T
        a=np.array([own.logprob(v,exact=True) for v in at.T])
        b=np.log(theirs(at))
        errors[name]=max(abs(a-b))
    return errors


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('repo',type=Path)
    base=ap.parse_args().repo
    output={'scipy_gaussian_kde_logdensity_absolute_error':validate_kde(base),
            'field_equation_checks':[verify_field(g) for g in [.05,.1,.2,.5,.75,1.]]}
    assert max(output['scipy_gaussian_kde_logdensity_absolute_error'].values())<1e-10
    assert max(x['max_fractional_scalar_eom_residual'] for x in output['field_equation_checks'])<1e-7
    Path(__file__).with_name('validation.json').write_text(json.dumps(output,indent=2)+'\n')
