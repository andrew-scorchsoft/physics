"""Independent direct theta evaluation on both versions of the angle contour."""
import numpy as np
from scipy.special import roots_legendre

def independent(alpha,lam,eps,N=128,NA=64,nt=6,double=True):
    L=alpha*lam
    C=(.5-3/(8*L**2))*(4*L**2+1)/(4*L**2-1)
    A=alpha*L
    t,weights=roots_legendre(N)
    ymax=np.log(2*L)
    b=np.exp((t-1)*ymax/2)[:,None]
    h=1+b*b
    x=2*L*b
    B=(x-1)**2/x**3
    dB=(-x*x+4*x-3)/x**3
    f=(C+eps*B)*(1-b*b)/h
    fp=eps*dB*(1-b*b)/h-4*(C+eps*B)*b*b/(h*h)
    D=1-b*L*f
    K=b+L*f
    a=A*A*b+K*D
    da=A*A*b+(b+L*fp)*D-K*b*L*(f+fp)
    r=np.sqrt((A*A*b*b-D*D)/(A*A-K*K))
    u=2*np.arctan(r)
    dT=(da-a*2*b*b/h)/np.sqrt(a*a-(A*h)**2)
    rho=np.exp(-np.arccosh(a/(A*h)))
    th3=1+2*sum(rho**(n*n) for n in range(1,nt))
    th4=1+2*sum((-rho)**(n*n) for n in range(1,nt))
    P=16/(th3*th4)**4
    ang,aw=roots_legendre(NA)
    s=np.exp(1j*np.pi*(ang+1)*(1 if double else .5))
    p=-1j*np.log((A*(b-r)+(D+K*r)*s)/(A*(b+r)+(D-K*r)*s))
    def th1(z):return sum((-1)**n*rho**(n*(n+1))*np.sin((n+.5)*z) for n in range(nt))
    def th2(z):return sum(rho**(n*(n+1))*np.cos((n+.5)*z) for n in range(nt))
    def E(z):return th1(z)/sum((-1)**n*rho**(n*(n+1))*(n+.5) for n in range(nt))
    ker=-th2(2*u)*th2(p-u)*E(p+u)/(th2(0)*E(2*u)*th2(p+u)*E(p-u))
    correction=(-P*ker*dT-8*(1-b*b)**2/(2*b*h))
    return ymax*weights @ correction @ aw/2
if __name__=='__main__':
    from check_shape_path import difference,exact_coefficient
    e,v=exact_coefficient()
    for eps in (-2,2,4):
        for a in (80,320,640):
            x=independent(a,a,eps)
            y=difference(a,a,eps)
            print(eps,a,'theta direct',x,'Fourier',y,'delta',x-y)
            assert abs(x-y)<3e-5
    print('Independent direct quadrature agrees.')
