#!/usr/bin/env python3
"""Independent polar quadrature of the scalar boundary diagnostic and symmetric edge-weight variant."""
import numpy as np
from scipy.integrate import simpson
from itertools import product
# Independent numerical technique: transform rescaled normal variables X,Z to half-polar,
# X=r cos(theta), Z=sqrt(B) r sin(theta), integrate r,theta,B with Simpson.
r=np.linspace(0,7,281)[:,None,None]
th=np.linspace(0,np.pi,211)[None,:,None]
B=np.linspace(1,2,81)[None,None,:]
X=r*np.cos(th); Z=np.sqrt(B)*r*np.sin(th)
measure=np.sqrt(B)*r

def integ(y,kind):
    u=y**(-.5); A=1+u*X; C=u*Z
    # Independently evaluate quadratic form via completion (positive Schur complement).
    q=X*X/A+(Z-C*X/A)**2/(B-C*C/A)
    # exact compact domain; for tested y≥4096 r up to 7 fits inside, tails exponentially small
    assert np.max(np.abs(u*X))<.25 and np.max(u*Z)<.25
    w={'body':1.,'linear_C':1+C,'edge_symmetric':1+A+B-C}[kind]
    z=w*np.exp(-np.pi*q)*measure/np.sqrt(A*B-C*C)
    return simpson(simpson(simpson(z,x=B.ravel(),axis=2),x=th.ravel(),axis=1),x=r.ravel(),axis=0)
f=(2*np.sqrt(2)-1)/(3*np.pi)
for y in [4096,16384,65536]:
    I0=integ(y,'body'); I1=integ(y,'linear_C'); IS=integ(y,'edge_symmetric')
    actual=(I1-I0)*np.sqrt(y)
    sym=(IS-3.5*I0)*np.sqrt(y)
    print(y,'C coefficient',actual,'vs',f,'symmetric edge coeff',sym,'vs',-f)
    assert abs(actual-f)<.001
    assert abs(sym+f)<.003
print('Independent polar/Simpson quadrature confirms both coefficient signs.')
