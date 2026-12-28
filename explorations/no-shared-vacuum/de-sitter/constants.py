"""Numbers used in PROOF.md: interval volume V(Z), and the mean number of links toward the scale that shrinks."""
import numpy as np
from scipy.integrate import quad
from math import pi,sqrt,cos,sin,exp,log,acosh
def V4(Z):
    """4-volume of the interval between points with X.Y=Z in dS_4: conformal time symmetric about 0,
    end points at t=-a,a on the same spatial point, Z=1+2tan^2 a (check: 1/cos^2 + tan^2)"""
    a=np.arctan(sqrt((Z-1)/2)); f=lambda t:(lambda c:4*pi*(c/2-sin(2*c)/4)/cos(t)**4)(a-abs(t))
    return 2*quad(f,0,a,epsabs=1e-12)[0]
if __name__=="__main__":
    print("V4(Z) against 4pi/3 ln Z:",[(Z,round(V4(Z),4),round(V4(Z)/(4*pi/3)-log(Z),4)) for Z in (1.5,3,10,100,1e4)])
    print("small Z check, V4/(pi tau^4/24):",V4(1+1e-3/2)/(pi*acosh(1+1e-3/2)**4/24))
    for rho in (.5,2,9,25):
        g=lambda Z:quad(lambda h:sqrt(max(0,1+h*h-2*h*Z)),-1,min(1,Z-sqrt(Z*Z-1)))[0]
        cut=np.concatenate([[1],1+np.logspace(-4,7,45)]); c=sum(quad(lambda Z:g(Z)*exp(-rho*V4(Z)),x,y,limit=200)[0] for x,y in zip(cut,cut[1:]))
        e=sum(quad(lambda Z:quad(lambda h:sqrt(max(0,1+h*h-2*h*Z)),0,min(1,Z-sqrt(Z*Z-1)))[0]*exp(-rho*V4(Z)),x,y,limit=200)[0] for x,y in zip(cut,cut[1:]))
        n=4*pi*rho*c; k2=rho/(24*pi**2)
        print(f"D=4 links rho={rho}: links nearer (whole space) {n:.3f}, in the expanding patch {4*pi*rho*e:.3f}; sqrt m = bound on mean W(x,x): {sqrt(k2*n):.4f}, patch {sqrt(k2*4*pi*rho*e):.4f}")
    print("Mean links of a point at mid-slab, D=4 rho=2, from the volume element used in PROOF.md (compare check.txt):")
    for T in (1,1.25,1.4):
        X=np.tan(T); g=lambda Z:quad(lambda q:sqrt(max(0,q*q-Z*Z+1)),sqrt(Z*Z-1),X)[0]; Zm=sqrt(1+X*X)
        cut=np.concatenate([[1],1+(Zm-1)*np.logspace(-4,0,20)]); print(T,round(2*2*4*pi*sum(quad(lambda Z:g(Z)*exp(-2*V4(Z)),x,y)[0] for x,y in zip(cut,cut[1:])),1))
