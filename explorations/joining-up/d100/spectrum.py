"""D100. Attack a putative energy threshold with coherent effects in a finite surrogate.
This is not a field discretisation. It tests the optimisation for an exponentially tilted vacuum."""
import numpy as np
from scipy.optimize import brentq


def test(R, E):
    levels=np.array([0.,1.,2.,3.])
    costs=np.exp(-R*levels)
    costs/=costs.sum()
    budget=np.exp(-R*E)
    f=np.sqrt([0.,.3,.2,.5])
    def vec(logs):
        v=f/(1+np.exp(logs)*costs)
        return v/np.linalg.norm(v)
    def loss(s):
        return np.log(costs@vec(s)**2)+R*E
    u=vec(brentq(loss,-5,4*R))
    # Positive direction of |f><f|-lambda rho, so the dual value must match.
    lam=np.exp(brentq(loss,-5,4*R))*np.dot(f,f/(1+np.exp(brentq(loss,-5,4*R))*costs))
    p=(u@f)**2
    # Check the rank-one eigenvalue by a scalar secular equation.
    top=brentq(lambda t:(f*f)@(1/(lam*costs+t))-1,1.e-12,2.)
    np.testing.assert_allclose(p,top+lam*budget,rtol=1.e-9)
    return p


if __name__=='__main__':
    for R in [5.,15.,40.,80.]:
        print(R,*(test(R,e) for e in (1.5,2.5)))
