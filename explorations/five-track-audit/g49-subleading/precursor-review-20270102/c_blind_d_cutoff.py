"""Nonzero Fourier coefficient e^{2 pi i k x} of KK-summed Taylor coefficients, with and without a sharp cutoff s'<Lam^2.
m^2=4pi^2(t^2+b^2y^2)/(V y). Full multiplet, N stripped. c0=int ds'/s' beta, c1=int ds'/s'^2 beta."""
import numpy as np
from numpy.polynomial.legendre import leggauss
xg,wg=leggauss(60)
def ft(fun,R,n,fac=1):  # int_{-R}^{R} cos(2 pi n t) fun(t), t=R sin th to soften edge
    P=max(4,int(4*n*R)+4); ed=np.linspace(0,np.pi/2,P+1); h=(ed[1:]-ed[:-1])/2; m=(ed[1:]+ed[:-1])/2
    th=(m[:,None]+h[:,None]*xg); t=R*np.sin(th); return 2*(wg*h[:,None]*R*np.cos(th)*np.cos(2*np.pi*n*t)*fun(t)).sum()
def coef(k,y,V,Lam):
    c0=c1=0
    for b in range(1,k+1):
        if k%b: continue
        n=k//b; R2=Lam**2*V*y/(16*np.pi**2)-b*b*y*y
        if R2<=0: continue
        m2=lambda t:4*np.pi**2*(t*t+b*b*y*y)/(V*y); be=lambda t:np.sqrt(np.clip(1-4*m2(t)/Lam**2,0,1))
        c0+=2*ft(lambda t:2*np.arctanh(be(t))-2*be(t),R2**.5,n); c1+=2*ft(lambda t:be(t)**3/(6*m2(t)),R2**.5,n)
    return c0,c1
sig=lambda p,k:sum(d**p for d in range(1,k+1) if k%d==0)
for k,y,V in((1,.3,1.),(2,.3,1.),(1,.3,.01)):
    ex=np.array([2*sig(-1,k)*np.exp(-2*np.pi*k*y), V/(12*np.pi)*sig(-1,k)*np.exp(-2*np.pi*k*y)])
    print('k,y,V',k,y,V,'exact',ex,'ratio',ex[1]/ex[0],'V/24pi',V/24/np.pi)
    for Lam in (3,10,30,100,300,1000,3000): print('   Lam',Lam,'Lam^2V',Lam**2*V,'ratio to exact',np.array(coef(k,y,V,Lam))/ex)
