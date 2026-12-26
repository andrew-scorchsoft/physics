"""Profile the DESI DR2 BAO vectors along the flat-lensing distance degeneracy.
See design.md and README.md. Uses the public all-tracer mean and covariance.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_triangular
from scipy.optimize import brentq, minimize_scalar
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
NODES, WEIGHTS = leggauss(48)
BASE = 0.2974618195058567


def model(z, omega, gamma):
    grid = 0.5 * z[:, None] * (NODES+1)
    r = 0.5*z * ((1/np.sqrt(omega*(1+grid)**3+1-omega))@WEIGHTS)
    inv_e = 1/np.sqrt(omega*(1+z)**3+1-omega)
    s = 1 + gamma*r
    if np.any(s <= 0):
        raise ValueError("flattened distance changes sign")
    dm, dh = r/s, inv_e/s**2
    return dict(DM_over_rs=dm, DH_over_rs=dh, DV_over_rs=np.cbrt(z*dm*dm*dh))


class Distances:
    def __init__(self, high=True):
        raw=np.array([x.split() for x in (HERE/'mean.txt').read_text().splitlines() if x and x[0]!='#'])
        z=raw[:,0].astype(float)
        take=z<= (3.0 if high else 2.0)
        self.z=z[take]
        self.kind=raw[take,2]
        self.data=raw[take,1].astype(float)
        self.cov=np.loadtxt(HERE/'cov.txt')[np.ix_(take,take)]
        self.chol=np.linalg.cholesky(self.cov)
        self.white=solve_triangular(self.chol,self.data,lower=True)

    def evaluate(self,omega,gamma):
        vectors=model(self.z,omega,gamma)
        shape=np.array([vectors[name][i] for i,name in enumerate(self.kind)])
        t=solve_triangular(self.chol,shape,lower=True)
        scale=(t@self.white)/(t@t)
        resid=self.white-scale*t
        return float(resid@resid),float(scale)

    def profile(self,gamma,fixed=False):
        f=lambda omega:self.evaluate(omega,gamma)[0]
        if fixed:
            omega=BASE
        else:
            lo,hi=.05,.8
            result=minimize_scalar(f,method='bounded',bounds=(lo,hi),options={'xatol':1e-12})
            omega=min((lo,result.x,hi),key=f)
        chi,scale=self.evaluate(omega,gamma)
        return chi,omega,scale


def main():
    rows=[]
    for high in (True,False):
        data=Distances(high)
        for fixed in (False,True):
            f=lambda g:data.profile(g,fixed)[0]
            scan=np.linspace(-.35,.4,151)
            values=np.array([f(g) for g in scan])
            j=int(np.argmin(values))
            if j==0 or j==len(scan)-1: raise ValueError("profile domain is too short")
            best=minimize_scalar(f,bounds=(scan[j-1],scan[j+1]),method='bounded',
                                 options={'xatol':1e-10}).x
            baseline=f(0)
            cut=lambda g:f(g)-f(best)-1
            left=next(g for g in scan[scan<best][::-1] if cut(g)>0)
            right=next(g for g in scan[scan>best] if cut(g)>0)
            lo=brentq(cut,left,best);hi=brentq(cut,best,right)
            for g in (0.,0.05,0.1,0.2,best,lo,hi):
                chi,om,scale=data.profile(g,fixed)
                rows.append([high,fixed,g,om,scale,chi,chi-baseline,best,lo,hi])
    # Independent direct quadrature and projective identity at known parameters.
    z=np.array([.4,1.,1.789])
    m=model(z,BASE,.2)
    r=np.array([quad(lambda t:1/np.sqrt(BASE*(1+t)**3+1-BASE),0,zz)[0] for zz in z])
    assert np.allclose(1/m['DM_over_rs']-1/r,.2,atol=1e-12)
    assert abs(rows[0][5]-10.271041002565)<1e-7
    with (HERE/'projective_bao.csv').open('w') as out:
        writer=csv.writer(out);writer.writerow(('include_z2.33','fixed_reference_omega','gamma','omega_reference',
        'distance_scale','chi2','delta_chi2_from_gamma0','best_signed_gamma','delta_one_lower','delta_one_upper'))
        writer.writerows(rows)
    for row in rows:
        if row[2] in (.2,0): print(row)


if __name__=='__main__':
    main()
