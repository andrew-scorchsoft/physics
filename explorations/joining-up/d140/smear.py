"""Coherent displacement of a smeared field. Try to amplify a tiny local signal."""
import numpy as np
from scipy.integrate import quad

# Smooth radial bump. Spherical Fourier convention is immaterial in the ratio.
def transform(k):
    factor = 4*np.pi/(2*np.pi)**1.5
    if k == 0:
        return factor*quad(lambda t:t*t*np.exp(-1/(1-t*t)),0,1)[0]
    return factor/k*quad(lambda t:t*np.exp(-1/(1-t*t)) if t<1 else 0,0,1,
                         weight='sin',wvar=k,epsabs=2e-13)[0]


def ratio(r, bound):
    def moment(n):
        return quad(lambda k:k*k*transform(k)**2/(k*k+r*r)**(n/2),
                    0,bound,points=[r,1,4,10,20],epsabs=1e-12)[0]
    return 2*np.sqrt(r*moment(2)/moment(1))


if __name__ == '__main__':
    for r in (1.,.1,.01,.001,.0001):
        print(r, ratio(r,80),ratio(r,160))
