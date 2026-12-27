"""Effect of slow uniform spin on the 0.3126 line: second-order Hartle-Thorne for eps=max(1+p,3p) (surface density 1, G=c=1).
Marginal star with spin = turning point of M at fixed J. C_eq = G M/(R_eq c^2), with R_eq the equatorial circumferential radius.
Checks: Newtonian flattening 5/4 Omega^2R^3/GM, and AlGendy & Morsink's fit R_pole/R_eq=1-(0.788-1.030 C) Omega^2R^3/GM (fit made for ordinary neutron stars)."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
pi=np.pi
def ht(pc,cap=3.,c2=1.):
    eos=lambda p:(1+p/c2,1/c2) if 1+p/c2>=cap*p else (cap*p,cap)
    ec=eos(pc)[0]; r0=1e-3*min(.3,np.sqrt(3*pc/2/pi))
    def f(r,u):
        m,p,nu,w,wp,m0,p0,h,v,hh,vh,N,N2,H=u; e,k=eos(max(p,0)); x=r-2*m; np_=2*(m+4*pi*r**3*p)/(r*x); ex=np.exp(-nu); j2=ex*(1-2*m/r); dj2=-8*pi*r*(e+p)*ex
        wpp=-4/r*wp-dj2/(2*j2)*wp-2*dj2/(r*j2)*w                       # (r^4 j w')'/r^4 + 4 j' w/r = 0
        dm=4*pi*r*r*e; dx=1-2*dm
        dq=(3*r*r*j2*w*w+r**3*dj2*w*w+2*r**3*j2*w*wp)/x-r**3*j2*w*w*dx/x**2
        dm0=4*pi*r*r*k*(e+p)*p0+j2*r**4*wp**2/12-r**3*dj2*w*w/3
        dp0=-m0*(1+8*pi*r*r*p)/x**2-4*pi*(e+p)*r*r/x*p0+r**4*j2*wp**2/12/x+dq/3
        S=-r**3*dj2*w*w/3+j2*r**4*wp**2/6; a=-np_+r/(x*np_)*(8*pi*(e+p)-4*m/r**3); b=4/(r*x*np_)
        nb=4*pi*r*r*(e+p)*np.exp(H)/np.sqrt(1-2*m/r)                    # n = (eps+p) e^(nu/2) up to a constant
        dv=-np_*h+(1/r+np_/2)*S; dh=a*h-b*v+(np_*r/2-1/(x*np_))*r**3*j2*wp**2/6-(np_*r/2+1/(x*np_))*r*r*dj2*w*w/3
        return [dm,-(e+p)*np_/2,np_,wp,wpp,dm0,dp0,dh,dv,a*hh-b*vh,-np_*hh,nb,nb*(m0/x+r*r*ex*w*w/3+k*p0),np_/2]
    ev=lambda r,u:u[1]
    ev.terminal=True; A=2*pi*(ec/3+pc)
    # centre: homogeneous h=r^2, v=-A r^4 ; particular starts with h=0, v= O(r^4) solved by the same leading balance
    jc2=1.; dj=-8*pi*(ec+pc)
    B=-dj/3   # S/r^4 -> -dj2/dr/r /3 w^2
    u0=[4*pi/3*ec*r0**3,pc-2*pi*(ec+pc)*(ec/3+pc)*r0**2,2*A*r0**2,1.,8*pi*(ec+pc)*2/5*r0,4*pi/15*(ec+pc)*(2+eos(pc)[1])*r0**5,r0**2/3,0.,B*r0**4/4,r0**2,-A*r0**4,0.,0.,A*r0**2]
    s=solve_ivp(f,(r0,3),u0,rtol=1e-10,atol=1e-14,method='DOP853',events=ev); R=s.t[-1]; m,p,nu,w,wp,m0,p0,h,v,hh,vh,N,N2,H=s.y[:,-1]
    g=np.exp(nu)/(1-2*m/R); w,wp=w,wp; J=R**4*wp/6; Om=w+2*J/R**3; ex=1/g      # time units: rescale so that e^nu(R)=1-2M/R
    sc=np.sqrt(g); j=1/sc                                                     # interior uses nu(0)=0; physical omega = omega_int/sqrt(g) and e^-nu_int = g e^-nu
    J=J*j;Om=Om*j; e=eos(0)[0]; dpdr=e*m/(R*(R-2*m)); xi0=p0*e/dpdr; dM=m0+4*pi*R*R*e*xi0+J*J/R**3
    dN=N2+4*pi*R*R*e*np.exp(H)*xi0/np.sqrt(1-2*m/R); mu=np.sqrt(1-2*m/R)/np.exp(H); law=dM/(J*Om/2+mu*dN)-1     # first law at fixed central pressure
    z=R/m-1; lg=np.log((z+1)/(z-1)); Q22=1.5*(z*z-1)*lg-(3*z**3-5*z)/(z*z-1); Q21=np.sqrt(z*z-1)*((3*z*z-2)/(z*z-1)-1.5*z*lg)
    a=np.array([[hh,-Q22],[vh,-2*m/np.sqrt(R*(R-2*m))*Q21]]); rhs=[J*J*(1/(m*R**3)+1/R**4)-h,-J*J/R**4-v]; c,Kq=np.linalg.solve(a,rhs); h2=h+c*hh; v2=v+c*vh
    wb=(Om-2*J/R**3); p2=-h2-R*R*wb*wb/(1-2*m/R)/3; xi2=p2*e/dpdr; k2=v2-h2
    n=m/(R**3)/Om**2                                                          # all second-order pieces per unit Omega^2 R^3/M
    return dict(M=m,R=R,C=m/R,I=J/Om,dM=dM*n/m,dRmean=xi0*n/R,dReq=(xi0-.5*(xi2+R*k2))*n/R,flat=-1.5*(xi2+R*k2)*n/R,A=dM/J**2,law=law,Q=1+1.6*Kq*m**4/J**2)
if __name__=='__main__':
    for pc in(.001,.01,.05,.3,.9432): a=ht(pc); print('pc %g C %.5f: flattening per Omega^2R^3/GM %.4f (Newtonian 1.25; fit %.3f), I/MR^2 %.4f (Newtonian 0.4)'%(pc,a['C'],a['flat'],.788-1.03*a['C'],a['I']/a['M']/a['R']**2),end=' '); lq=np.log(a['Q']); print('| first law off by %.1e | Ibar %.3f, I-Q relation (Yagi-Yunes fit, recalled) gives %.3f'%(a['law'],a['I']/a['M']**3,np.exp(1.35+.697*lq-.143*lq**2+.0994*lq**3-.0124*lq**4)))
    def spun(cap,c2,lab,line):
        M=lambda p:ht(p,cap,c2)['M']; d=lambda F,p,h=.02:(F(p*(1+h))-F(p*(1-h)))/(2*h*p); dd=lambda F,p,h=.02:(F(p*(1+h))+F(p*(1-h))-2*F(p))/(h*p)**2
        pc=brentq(lambda p:d(M,p,.005),.3,4); a=ht(pc,cap,c2); Ap=d(lambda p:ht(p,cap,c2)['A'],pc); J2=a['I']**2*a['M']/a['R']**3       # J^2 for Omega^2R^3/GM=1
        sh=-J2*Ap/dd(M,pc); Cp=d(lambda p:ht(p,cap,c2)['C'],pc)*sh/a['C']; fix=a['dM']-a['dReq']
        print('%s: pc %.4f C %.5f flattening %.3f (fit %.3f). Per unit w=Omega^2R^3/GM: dM/M %.3f, dReq/R %.3f, C_eq at fixed pc %+.3f, shift of the marginal pc (relative) %+.3f, so C_eq limit %+.3f'%(lab,pc,a['C'],a['flat'],.788-1.03*a['C'],a['dM'],a['dReq'],fix,sh/pc,fix+Cp))
        for Ms,fr in((1.4,205),(1.44,205),(2.0,205),(1.4,346),(2.0,346),(2.073,346)):
            R=1.476625e5*Ms/a['C']; w=(2*pi*fr)**2*R**3/(1.32712e26*Ms); print('   %.3f suns at %d Hz: w %.5f, line moves from C %.5f to %.5f, R from %.3f to %.3f km'%(Ms,fr,w,a['C'],a['C']*(1+w*(fix+Cp)),R/1e5,R/1e5/(1+w*(fix+Cp))))
    spun(3.,1.,'p<=eps/3',0); spun(0.,1/3,'sound^2<=1/3',0); spun(0.,1.,'causal',0)
