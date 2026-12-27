"""G25: table of thin-shell losses (C=2, critical mass) and the explicit lambda=2.17569 law."""
import numpy as np
from mpmath import mp, mpf, quad, exp, log, sqrt
from scipy.integrate import solve_ivp
j=.5
for al,p in ((1e-2,.046772916),(1e-3,.041255441),(1e-4,.040862467),(1e-5,.040826001)):
    b=j*np.sqrt(1-al*al); rp=(2*b+np.sqrt(b*b+3*al*al))/3; m=rp/2*(al*al-(b-rp)**2); C=2
    # w=1/vdot, state (w,tau) against x=sqrt(r) (removes the end singularity); mass present from t=0+
    def f(x,z):
        r=x*x; y=b-r; w=z[0]; yd=(w-(al*al-y*y-2*m/r)/w)/2; return [-2*x*(y+m/r**2)/yd,-2*x/yd]
    # regular start in log y to y=.4b, then x to 0
    g=lambda s,z:[(np.exp(s)+m/(b-np.exp(s))**2)*np.exp(s)/((z[0]-(al*al-np.exp(2*s)-2*m/(b-np.exp(s)))/z[0])/2),np.exp(s)/((z[0]-(al*al-np.exp(2*s)-2*m/(b-np.exp(s)))/z[0])/2)]
    q=solve_ivp(g,(np.log(C*al),np.log(.4*b)),[al*(1+C),0.],rtol=1e-12,atol=1e-16,method='DOP853')
    q=solve_ivp(f,(np.sqrt(.6*b),1e-7),q.y[:,-1],rtol=1e-12,atol=1e-16,method='DOP853')
    print('alpha=%g thin-shell loss to r=0: mine %.9f  paper %.9f'%(al,np.log(b/(C*al))-q.y[1,-1],p))
mp.dps=20; x0=mpf(25)/9; A=mpf(5)/4; a=lambda t:exp(-1/t) if t>0 else mpf(0); St=lambda t:a(t)/(a(t)+a(1-t))
be=lambda x:1+St((x-2)/(x0-2))*(1/(2*(5*sqrt(x)/4-1))-1); u0=A-1/sqrt(x0)
u=lambda x:u0*exp(-quad(lambda z:be(z)/z,[x,(x+x0)/2,x0])); k=u(mpf(2))/2
W0=A*x0-2*sqrt(x0)+3-quad(u,[2,2.2,2.4,2.6,x0])-k*2
print('explicit law: lambda',W0,'k',k,'(paper 2.1756907866, 0.2523847008)')
