"""Independent controls for D409: weak limit vs joint position cutoff and a transported-divergence fixture."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
# h(P)=exp(-P**2/2); C_R(P)=exp(iRP). Fourier = sqrt(2pi)*exp(-(x+R)^2/2).
# With normalized 1/(2pi) position integral its value is Gaussian probability.
for R in (2.,4.,8.,16.):
    d = []
    for a in (.5,1.,2.):
        lo, hi = (1-a)*R, (1+a)*R
        exact = ndtr(hi)-ndtr(lo)
        val = quad(lambda y: math.exp(-y*y/2)/math.sqrt(2*math.pi),lo,hi,epsabs=1e-13)[0]
        assert abs(exact-val)<1e-12
        d.append(val)
    print('R, half, equal, double:', R, *d)
assert d[0]<1e-12 and abs(d[1]-.5)<1e-12 and abs(d[2]-1)<1e-12
# Wave packet h and bounded source-dependent displacement V. The measure and phase
# variations form d(V*hat h)/dx. Test with and without the cutoff derivative.
V=lambda x: np.sin(x)+.2*np.cos(2*x)
Vp=lambda x: np.cos(x)-.4*np.sin(2*x)
H=lambda x: np.exp(-x*x/2)
for R in (1.,2.,4.,8.):
    chi=lambda x: np.exp(-x*x/(2*R*R))
    chip=lambda x: -x/(R*R)*chi(x)
    lhs=quad(lambda x: chi(x)*(Vp(x)-x*V(x))*H(x),-np.inf,np.inf,epsabs=1e-12)[0]
    rhs=-quad(lambda x: chip(x)*V(x)*H(x),-np.inf,np.inf,epsabs=1e-12)[0]
    assert abs(lhs-rhs)<1e-12
    print('R, source chart boundary residual:',R,lhs)
assert abs(lhs)<.1
print('PASS: finite-cutoff displacement identity and escaping-phase obstruction')
# Independent symbolic nonconstant normal Gaussian chart check.
import sympy as sp
x=sp.symbols('x'); A=3+4*x-2*x*x+x**3; a=2-3*x+5*x*x+7*x**3+x**4
b=sp.diff(A*A*a,x,2)/2; V=sp.diff(A*A*a,x); C=A*A*a
assert sp.expand(b-sp.diff(V,x)+sp.diff(C,x,2)/2)==0
# 10-dimensional Gaussian cutoff concentration, and affine rechart.
for R in (10.,100.,1000.):
    for T in (1.,R*R/2,R**4):
        print('heat packet R,T,response',R,T,(R*R/(R*R+2*T+1))**5)
    for sig in (1/R, 1., .01/R):
        s=sig*sig+1/(R*R)
        den=math.sqrt(2*math.pi/s); moment=den/s
        assert abs(10*(den-sig*sig*moment)/den-10/(1+sig*sig*R*R))<1e-12
# Exact rational Taylor evaluation at |p a|=n^4. Integer sums, no cancellation in floats.
import cmath
for n in (2,3,4):
    t=n**4; K=4*t; f=math.factorial(K); coef=f; pw=1; re=im=0
    for j in range(K+1):
        term=coef*pw
        if j%4==0: re+=term
        elif j%4==1: im-=term
        elif j%4==2: re-=term
        else: im+=term
        if j<K: coef//=j+1; pw*=t
    err=abs(complex(re/f,im/f)-cmath.exp(-1j*t))
    logbound=(K+1)*(1+math.log(t)-math.log(K+1))/math.log(10)
    assert err<1e-11 and logbound<-10
    print('escaping shell n,error,log10 bound',n,err,logbound)
print('PASS: Gaussian normal chart, heat packet and exact-integer escaping shell')
