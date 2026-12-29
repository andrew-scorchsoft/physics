#!/usr/bin/env python3
"""Referee's own fit, written from 1005.2885 (Eqs 2.1-2.3) and 2503.14738 (Table IV in D_V, D_M/D_H form; Eqs A1-A2). About 30 s.
f(R) = R - (sqrt|R|/L0)/(1+zeta*sqrt|R|*L0). zeta=0 is the simple model; zeta of order one is the paper's own Eq. 2.3.
Integrated in (H, ln R) from z=30 with a stiff solver, GR expansion before that. m = 1/L0^2, H in 100 km/s/Mpc."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import minimize
c0=2997.92458; Or=2.473e-5*(1+0.2271*3.044)
bg=[(.295,7.942,.075)]
T=[(.51,12.720,.099,.622,.017,.050),(.706,16.050,.110,.892,.021,-.018),(.934,19.721,.091,1.223,.019,.056),(1.321,24.252,.174,1.948,.045,.202),(1.484,26.055,.398,2.386,.136,.044),(2.33,31.267,.256,4.518,.097,.574)]
mu=np.array([.01041,.02223,.14208]);Ci=np.linalg.inv(1e-9*np.array([[.006621,.12444,-1.1929],[.12444,21.344,-94.001],[-1.1929,-94.001,1488.4]]))
def chi(Hz,ob,obc,fr=None):
    rd=147.05*(fr if fr else (ob/.02236)**-.13*(obc/.1432)**-.23)

    D=lambda z:quad(lambda y:c0/Hz(y),0,z,limit=200,epsrel=1e-7)[0]
    z,m,s=bg[0];q=((z*D(z)**2*c0/Hz(z))**(1/3)/rd-m)**2/s**2
    for z,v,sv,r,sr,rho in T:
        d=D(z);h=c0/Hz(z);a=((z*d*d*h)**(1/3)/rd-v)/sv;b=(d/h-r)/sr;q+=(a*a+b*b-2*rho*a*b)/(1-rho*rho)
    if fr: return q
    g1=.0783*ob**-.238/(1+39.5*ob**.763);g2=.56/(1+21.1*ob**1.81);zs=1048*(1+.00124*ob**-.738)*(1+g1*obc**g2)
    r=quad(lambda a:c0/np.sqrt((Or+obc*a)*3*(1+31500*ob*(2.7255/2.7)**-4*a)),0,1/(1+zs))[0]
    I=quad(lambda u:c0/Hz(np.exp(u)-1)*np.exp(u),0,np.log(31.),limit=300)[0]+quad(lambda u:c0/Hz(np.exp(u)-1)*np.exp(u),np.log(31.),np.log(1+zs),limit=300)[0]
    return q,r/I

nu=.06/93.14
def solveZ(om,m,zt,zs=30.):
    from scipy.optimize import brentq
    sm=np.sqrt(m); X=lambda R:np.sqrt(R)/sm
    f=lambda R:R-m*X(R)/(1+zt*X(R)); F=lambda R:1-.5/X(R)/(1+zt*X(R))**2
    FR=lambda R:(1/(4*m*X(R)**3))*(1/(1+zt*X(R))**2)+ (.5/X(R))*2*zt/(1+zt*X(R))**3/(2*m*X(R))
    x0=-np.log(1+zs); g=3*om*np.exp(-3*x0)
    R=brentq(lambda R:F(R)*R-2*f(R)+g,.8*g,5*g); Rp=-3*g*1.0
    rho=lambda x:Or*np.exp(-4*x)+om*np.exp(-3*x)
    H=np.sqrt((rho(x0)+(F(R)*R-f(R))/6)/(F(R)+FR(R)*Rp))
    def rhs(x,v):
        H,l=v;R=np.exp(l); return [(R/6-2*H*H)/H, ((rho(x)+(F(R)*R-f(R))/6)/H**2-F(R))/FR(R)/R]
    s=solve_ivp(rhs,(x0,0),[H,np.log(R)],method="Radau",rtol=1e-7,atol=1e-9,dense_output=True)
    if not s.success: raise ValueError
    x1=x0; hh=lambda z:np.sqrt(Or*(1+z)**4+om*(1+z)**3+(H*H-rho(x0)))
    return lambda z:s.sol(-np.log(1+z))[0] if -np.log(1+z)>x0 else hh(z)
cal=.0104110/chi(lambda z:np.sqrt(Or*(1+z)**4+(.14237+nu)*(1+z)**3+.6736**2-.14237-nu-Or),.02237,.14237)[1]
def tot(Hz,ob,obc):
    q,th=chi(Hz,ob,obc);d=np.array([th*cal,ob,obc])-mu;return q+d@Ci@d
L=lambda om,h:(lambda z:np.sqrt(Or*(1+z)**4+om*(1+z)**3+h*h-om-Or))
def g(p,mk):
    try: return tot(mk(p[1]/10+nu,p[2]),p[0]/100,p[1]/10)
    except Exception: return 1e6
o=dict(xatol=1e-3,fatol=.05,maxiter=200)
print("LCDM",minimize(g,[2.24,1.40,.68],args=(L,),method="Nelder-Mead",options=o).fun,flush=True)
for zt,m0 in ((0.,.42),(1.,2.8),(1.,1.6)):
    r=minimize(g,[2.27,1.36,m0],args=(lambda om,m:solveZ(om,m,zt),),method="Nelder-Mead",options=o); print("zeta",zt,"chi2",round(r.fun,1),r.x,flush=True)
for nm,mk,p0 in (("LCDM",lambda om:L(om,.68),.14),("zeta 0",lambda om:solveZ(om,1.,0.),.10)):      # BAO alone, free ruler length
    r=minimize(lambda p:chi(mk(p[0]),0,0,p[1]) if p[0]>.02 else 1e6,[p0,1.],method="Nelder-Mead",options=dict(xatol=1e-4,fatol=1e-2)); print("BAO alone",nm,round(r.fun,1),r.x)
