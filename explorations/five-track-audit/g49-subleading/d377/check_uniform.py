#!/usr/bin/env python3
"""D377 genuine mixed moments and a quadratic-source finite contact diagnostic."""
import numpy as np
from scipy.integrate import quad
from math import log,pi,exp
import sympy as s
import mpmath as m
# exact mixed S² coefficient and independent shape/length integrations
for R in (.3,1.,4.):
    f=lambda b:(1/(R+b)-b/(R+b)**2+b*b/(3*(R+b)**3))/b
    a=quad(f,R,np.inf)[0]
    # shape x integration after radial lower bound t>=R/min(x,1-x)
    b=quad(lambda x:x*x/(1-x)*min(x,1-x)/R,0,1,points=[.5])[0]
    exact=(log(2)-3/8)/R
    assert abs(a-exact)<1e-10 and abs(b-exact)<1e-10
    print('R',R,'mixed S²',(a/2)/(4*pi)**5)
    for m0 in range(4):
        for n in range(4-m0):
            v=quad(lambda x:x**(2+m0+n)*(1-x)**(m0-1)*min(x,1-x)/R,0,1,points=[.5])[0]
            assert 0<v<2/R
# exact transverse kernel identity, protected mass/kinetic subtractions
m.mp.dps=45
C=(4*m.pi)**-3
for L in (m.mpf('.4'),m.mpf(2)):
    for Q in (m.mpf('.0001'),m.mpf('.03'),m.mpf(2)):
        I=C*m.quad(lambda t:t**-3*m.exp(-t*Q),[L,m.inf])
        J=3*C*m.quad(lambda t:t**-4*m.exp(-t*Q),[L,m.inf])
        K=C*L**-3*m.exp(-L*Q)
        assert abs(J-K+Q*I)<m.mpf('1e-38')
        A=m.mpf('1.3');B=m.mpf('-.8')
        sig=A*K+(B-A)*Q*I
        sub=(sig-A*C*L**-3-Q*C*L**-2*(-A+(B-A)/2))/Q**2
        rep=A*C/L*m.quad(lambda u:(1-u)*m.exp(-u*L*Q),[0,1])+(B-A)*(I-C/(2*L*L))/Q
        assert abs(rep-sub)<m.mpf('1e-33')
        assert abs(sub)<=C/L*(abs(A)/2+abs(B-A))
        I2=C*m.quad(lambda t:(t-L)*t**-3*m.exp(-t*Q),[L,m.inf])
        assert abs(I2-C*m.quad(lambda t:t**-2*m.exp(-Q*t),[L,m.inf])+L*I)<m.mpf('1e-38')
    z=C*m.quad(lambda t:(t-L)/t**3,[L,m.inf])
    assert abs(z-C/(2*L))<m.mpf('1e-38')
# actual 2-form longitudinal projection and Hodge isometry
for k,q in ((np.array([1.,2.,3.,4.]),np.ones(6)),(np.array([2.,-1.,.5,.3]),np.arange(6)*.4)):
    av=np.array([1.,-1.,2.,.5]);av-=k*np.dot(k,av)/np.dot(k,k)
    K=np.r_[k,q];a=np.r_[av,np.zeros(6)];F=np.outer(K*([1]*4+[0]*6),a)-np.outer(a,K*([1]*4+[0]*6))
    Q=np.dot(k,k);K2=np.dot(K,K)
    co=K@F
    FL=(np.outer(K,co)-np.outer(co,K))/K2
    assert abs(np.sum(F*FL)/2-Q**2*np.dot(av,av)/K2)<1e-10
    star=np.zeros((10,10))
    for i in range(4):
      for j in range(4):
       star[i,j]=sum(float(s.LeviCivita(i,j,l,n))*F[l,n]/2 for l in range(4) for n in range(4))
    assert np.max(abs(K@star))<1e-10
    assert abs(np.sum(star**2)-np.sum(F**2))<1e-10
# Individual transverse-displacement graviton source in de Donder gauge.
for q in (0.2,1.3):
    rr=np.arange(1.,5.); Q=np.dot(rr,rr); P=np.zeros((10,10));P[:4,:4]=np.eye(4)
    S=q*P; S[:4,4]=rr; S[4,:4]=rr
    gnorm=np.sum(S**2)-np.trace(S)**2/8
    assert abs(gnorm-(2*q*q+2*Q))<1e-12
# NS/RR gauge-dependent C2 numerical consistency in canonical source units.
T3=2.3; kap=.8; cc=kap*np.sqrt(T3/2)
assert abs(4*cc**2-2*kap**2*T3)<1e-14
# inherited-stub finite derivative, independent finite difference
for R in (m.mpf('.3'),m.mpf(7),m.mpf(120)):
    def T(S):return (4*m.pi)**-2*m.quad(lambda t:m.exp(-S*2*R*t/(t+2*R))/(t+2*R)**2,[R,m.inf])
    expected=-4/(9*(4*m.pi)**2)
    deriv=-(4*m.pi)**-2*m.quad(lambda t:2*R*t/(t+2*R)**3,[R,m.inf])
    h=m.mpf('1e-10')/R
    check=(T(h)-T(-h))/(2*h)
    assert abs(deriv-expected)<m.mpf('1e-35') and abs(check-expected)<m.mpf('1e-19')
    assert abs(T(0)-1/(3*R*(4*m.pi)**2))<m.mpf('1e-35')
    print('R',R,'inherited-stub derivative',m.nstr(deriv,15))
print('PASS mixed collar all-ratio moments, transverse source/gauge projections and finite collapse diagnostic')
