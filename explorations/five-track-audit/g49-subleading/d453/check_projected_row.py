"""Independent hostile checks; finite arithmetic fixtures, not a physical amplitude."""
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta
from math import pi,log
for n in (32,128,512,2048):
    om=np.arange(n,dtype=float)+.5;m=np.arange(1,n+1,dtype=float)
    o=om[:,None]; k=m[None,:]; e=o+k
    bos=k/(o*e**2)
    fer=1/e**2
    a=bos.sum()
    print(n,a,(a-.5*log(n)**2)/log(n),fer.sum()/log(n))
    # norm bounds for J projected short at all h,T; one unit slope, divide pi**2
    assert (bos/e**2).sum() <= 7*zeta(3)/2
    assert (bos/e).sum() <= pi*pi/2
    assert (fer/e**2).sum() <= 7*zeta(3)/3
    assert (fer/e).sum() <= pi*pi/4
    for h in (0.,.0625,1.,100.):
        E=h+e
        for T in (.1,1.,100.):
            f=-np.expm1(-T*E)/E
            assert (bos*f*f).sum() <= 7*zeta(3)/2
            assert (bos*f*f*E).sum() <= pi*pi/2
            assert (fer*f*f).sum() <= 7*zeta(3)/3
            assert (fer*f*f*E).sum() <= pi*pi/4
            E1=h+om; f1=-np.expm1(-T*E1)/E1
            # linear physical r²/(2pi⁴alpha') = 2h/pi²
            assert np.sum(2*h*f1*f1/(pi*pi*om**3)) <= pi*pi/12
            assert np.sum(2*h*f1*f1*E1/(pi*pi*om**3)) <= 14*zeta(3)/(pi*pi)
    if n==2048:
        for stub in (.01,.03,.1,.5):
            total=np.sum(bos*np.exp(-2*stub*e)); inte=quad(lambda u:(u-2*stub)*np.log(1/np.tanh(u/4))/(4*np.sinh(u/2)**2),2*stub,80,epsabs=1e-10)[0]
            assert abs(total-inte)<1e-8
            print('stub',stub,total,inte)
print('all uniform projected row bounds and fixed-stub integral passed')
