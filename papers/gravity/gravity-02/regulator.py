"""Analytic norm envelopes for the proposed regulated Hamiltonian.

No truncation of oscillator occupation numbers. Values are upper bounds
on the distance to a scalar in units 2/g for a=1, b=2, g=1.
"""
import numpy as np
from numpy.polynomial.hermite import hermgauss
from energy import write

def pair_check(r):
    # Gaussian quadrature for the overlap kernel of the translated ground states.
    x,w=hermgauss(60)
    w=w/np.sqrt(np.pi)
    kernel=np.exp(-.25*r*r*(x[:,None]-x[None,:])**2)
    gram=np.sqrt(w[:,None]*w[None,:])*kernel
    purity=(gram**2).sum()
    norm=np.sqrt(np.linalg.eigvalsh(gram)[-1])
    bound=(1+r*r)**(-1/8)
    assert abs(purity-(1+r*r)**(-.5))<1e-12 and norm<bound
    assert abs(norm-np.sqrt(2/(1+np.sqrt(1+r*r))))<1e-12
    return norm,bound

def envelope(n):
    d=1/n
    z=1+d*(np.arange(n)+.5)
    coeff=z**(-3)
    loss=np.r_[coeff[:-1]-coeff[1:],coeff[-1]]
    # Worst ratio occurs in the first pair. The spectral gap controls the
    # difference of each half-step from its conditional ground projection.
    ratio=z[0]/z[1]
    error=np.exp(-n/4)
    norm,bnd=pair_check(ratio)
    c=min(1.,bnd+2*error)
    tail=c**(2*((1+np.arange(n))//2))
    assert np.isclose(sum(loss),coeff[0])
    return (n,d,norm,bnd,c,-n/(4*np.log(10)),float(loss@tail/coeff[0]))
if __name__=='__main__':
    data=[envelope(2**k) for k in range(3,16)]
    assert data[-1][-1]<.002
    write('regulator.csv',[('cells','width','pair_norm_quadrature','pair_bound','half_step_pair_bound',
                            'raw_log10_bound','shifted_relative_bound')]+data)
    print(data[-1])
