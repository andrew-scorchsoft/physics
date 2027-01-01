"""Double-seam check for the unrescaled Agmon COO chart. No file output."""
from math import atan, pi, sin, cos, tan, exp, log, sqrt
from scipy.integrate import quad

def difference(alpha,lam,n=8):
    L=alpha*lam
    C=(.5-3/(8*L**2))*(4*L**2+1)/(4*L**2-1)
    def integrand(y):
        b=exp(y)
        s=2*b/(1+b*b)
        c=(1-b*b)/(1+b*b)
        h=1/(alpha*L*s)
        k=h*c-C*c/alpha
        dk=-h+C*s*s/alpha
        R=1+h*h-k*k
        D=sqrt(R*R-4*h*h)
        rho=2*h/(R+D)
        q=rho*rho
        dT=(c*R-2*c*h*h-2*k*dk)/D
        r=b*sqrt((1-(h+k)**2)/(1-(h-k)**2))
        u=2*atan(r)
        Z=(b-r)/(b+r)
        P=16
        K=-.5/tan(u)
        for m in range(1,n+1):
            P*=((1+q**m)/(1-q**m))**8
            K+=sin(2*m*u)*(4*Z**(2*m)/(1-q**(2*m))-2*q**m/(1-q**m))
        return -P*K*dT-8*c*c/s
    return 2*quad(integrand,-log(2*L),0,epsabs=1.e-8,epsrel=1.e-9)[0]
if __name__=='__main__':
    for a in (20,40,80,100,160,320,640,1000,1600):
        print(a, *(round(v,8) for v in (difference(a,a),difference(a,a,5),difference(a,2),difference(a,2)*a/2)))
