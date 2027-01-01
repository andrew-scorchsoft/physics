"""A.27 isolated finite-stub wall, direct theta contour using D404 exact residue formulae.
The central and other interfaces are not computed by this script.
"""
import numpy as np
from scipy.special import roots_legendre

def wall(alpha, lam, eps=0., N=128, NA=48, nt=6):
    L=alpha*lam
    C=(.5-3/(8*L**2))*(4*L**2+1)/(4*L**2-1)
    A=alpha*L
    t,weights=roots_legendre(N)
    ymax=np.log(2*L)
    b=np.exp((t-1)*ymax/2)[:,None]
    s=2*b/(1+b*b); c=(1-b*b)/(1+b*b)
    x=2*L*b
    B=(x-1)**2/x**3; dB=(-x*x+4*x-3)/x**3
    f=(C+eps*B)*c
    df=eps*dB*c-(C+eps*B)*s*s
    D=1-b*L*f; K=b+L*f
    a=A*A*b+K*D
    da=A*A*b+(b+L*df)*D-K*b*L*(f+df)
    Rr=np.sqrt((A*A*b*b-D*D)/(A*A-K*K))
    u=2*np.arctan(Rr)
    h=1/(A*s); k=h*c-f/alpha
    dh=-c*h; dk=-h-df/alpha
    dylogr=1-(h+k)*(dh+dk)/(1-(h+k)**2)+(h-k)*(dh-dk)/(1-(h-k)**2)
    uy=np.sin(u)*dylogr
    Ty=(da-a*2*b*b/(1+b*b))/np.sqrt(a*a-(A*(1+b*b))**2)
    rho=np.exp(-np.arccosh(a/(A*(1+b*b))))
    th3=1+2*sum(rho**(n*n) for n in range(1,nt))
    th4=1+2*sum((-rho)**(n*n) for n in range(1,nt))
    P=16/(th3*th4)**4
    ang,aw=roots_legendre(NA); z=np.exp(1j*np.pi*(ang+1))
    p=-1j*np.log((A*(b-Rr)+(D+K*Rr)*z)/(A*(b+Rr)+(D-K*Rr)*z))
    def th1(w,d=0): return sum((-1)**n*rho**(n*(n+1))*(n+.5)**d*np.sin((n+.5)*w+d*np.pi/2) for n in range(nt))
    def th2(w,d=0): return sum(rho**(n*(n+1))*(n+.5)**d*np.cos((n+.5)*w+d*np.pi/2) for n in range(nt))
    def F(w): return th1(w,1)/th1(w)
    def G(w): return th2(w,1)/th2(w)
    rm,rp=p-u,p+u
    R=th2(rm)*th1(rp)/(th2(rp)*th1(rm))
    delta=Ty/(2*np.tan(u))
    M=Ty*(F(2*u)+F(rm)-G(rp))
    G1=Ty*(G(rp)-F(rp))+delta
    G2=R**2*(2*uy+Ty*(G(rm)+2*G(rp)-3*F(rm))+delta)
    V1=P*M
    V2=P/8*(10*M+G1+G2)
    v01=8*c*c/s
    v02=12*c*c/s+4*s
    D1=ymax*weights@(V1-v01)@aw/2
    D2=ymax*weights@(V2-v02)@aw/2
    return D1,D2
if __name__=='__main__':
    for e in (0.,1.,-2.):
        for a in (40,80,160,320,640):
            t,v=wall(a,a,e)
            print(e,a,t,v,'second/transverse',v/t)
            if a==640:
                target=1.5*(272/3-4*e/3-16*e*e/105)
                assert abs(v-target)<.01
                assert abs(v-1.5*t)<1e-5
        print()
