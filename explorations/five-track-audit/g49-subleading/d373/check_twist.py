"""Noncompact ND interval on cylinder: real boson normalized Green."""
import numpy as np
from numpy import pi
from scipy.linalg import solve
from scipy.special import roots_chebyu

def correction(T,W,a,N,order=160,wall='D'):
    """A0=pi/2 diag(1,...,N). Smooth DtN correction B."""
    t,weight=roots_chebyu(order)
    theta=np.arccos(t)
    U=np.sin(theta[:,None]*np.arange(1,N+1)[None,:])/np.sin(theta[:,None])
    x=a*t; d=x[:,None]-x[None,:]
    z=pi*d/T
    out=np.zeros_like(d)
    mask=abs(z)>1e-3
    out[mask]=-pi/T**2*(1/np.sin(z[mask])**2-1/z[mask]**2)
    zz=z[~mask]
    out[~mask]=-pi/T**2*(1/3+zz**2/15+2*zz**4/189)
    c0=1/W if wall=='D' else 0
    out+=c0/T
    for n in range(1,500):
        kn=2*pi*n/T; e=np.exp(-2*kn*W)
        corr=(2*kn*e/(1-e)) if wall=='D' else (-2*kn*e/(1+e))
        if abs(corr)<1e-18:break
        out+=2*corr/T*np.cos(kn*d)
    wU=weight[:,None]*U
    B=a*a*wU.T@out@wU
    n=np.arange(1,N+1); A0=pi/2*n
    A=np.diag(A0)+B
    assert np.linalg.eigvalsh(A)[0]>0
    # Resolvent correction, no divergent endpoint sum in unperturbed basis
    vL=np.sqrt(2/a)*n*(-1.)**(n-1)
    vR=np.sqrt(2/a)*n
    delta=-2*pi*(vL/A0)@B@solve(A,vR,assume_a='pos')
    end=2/a+delta # alpha'=1; exact infinite-halfplane baseline
    return end,delta,B

if __name__=='__main__':
    for wall in ['D','N']:
        for l in [.8,1.2]:
            vals=[correction(2,1,l/2,n,order=160,wall=wall)[0] for n in [8,16,32,48]]
            print(wall,'Narc',l,vals, 'raised holomorphic',-vals[-1]/16)
            assert abs(vals[-1]-vals[-2])<1e-10
            q=correction(2,1,l/2,32,order=100,wall=wall)[0]
            assert abs(q-vals[-1])<1e-9
        # shrink N arc; relative endpoint calibration 2/a -> 1
        a=.005
        val=correction(2,1,a,12,wall=wall)[0]
        print('collision',wall,val*a/2)
        assert abs(val*a/2-1)<3e-4
        # isolated disk half-plane limit at fixed length
        a=.4
        val=correction(100,100,a,12,wall=wall)[0]
        print('long both',wall,val*a/2)
        assert abs(val*a/2-1)<1e-3
    # Long open cylinder with D spectator: exponential conformal map to UHP.
    for a in [.2,.4,.8]:
        val=correction(60,1,a,32,wall='D')[0]
        exact=2*pi/np.sinh(pi*a)
        assert abs(val-exact)<2e-11
        print('long open D exact',a,val,exact)
    print('all normalized scalar endpoint checks passed')
