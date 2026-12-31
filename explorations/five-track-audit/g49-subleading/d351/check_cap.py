"""Signed tests in CAP.md, omitting the common i."""
from scipy.integrate import quad
from math import pi, sin, cos, cosh, sinh, log, log1p, exp
from cmath import phase, exp as cexp

def integrate(f,a,b):
    return quad(f,a,b,epsabs=1.e-12,epsrel=1.e-12)[0]

for R in [0.09,0.011,0.0001]:
    def Z(t):
        return -1+R*cexp(1j*t)
    def form(t):
        z=Z(t)
        return 2*((2/(z+1)-1/z)*1j*R*cexp(1j*t)).imag
    for a,k in [(0.,pi),(.13,2.46)]:
        val=integrate(form,a,k)
        ref=4*(k-a)-2*(phase(Z(k))-phase(Z(a)))
        assert abs(val-ref)<1.e-10
        if a==0:
            for W in [2.e-5,.02]:
                b=W/2
                cap=integrate(lambda w:1/(1-w),b,W)*val
                assert abs(cap+4*pi*log1p(-W)-4*pi*log1p(-b))<2.e-12
    seam=integrate(lambda t:-log(abs(Z(t)))*form(t),0,pi)
    def annulus(r):
        return integrate(lambda t:2*(r-2*cos(t))/(1-2*r*cos(t)+r*r),0,pi)
    hole=integrate(annulus,0,R)
    assert abs(hole-pi*log1p(-R**2))<2.e-12 and abs(hole+seam)<2.e-12

for test in [lambda t:1, lambda t:exp(-t*t)*(1+0.25*t)]:
    diffs=[]
    for eta in [.1,.01,.001,.0001,.00001]:
        def angular(t):
            return 2*sin(eta)*(1/(2*(sinh(t/2)**2+sin(eta/2)**2))-1/(cosh(t)+cos(eta)))
        points=[0,eta,10*eta,100*eta,20]
        result=sum(integrate(lambda t:(test(t)+test(-t))*angular(t),a,k)
                   for a,k in zip(points,points[1:]))
        diffs.append(abs(result-4*pi*test(0)))
    assert all(diffs[j+1]<.12*diffs[j] for j in range(4)) and diffs[-1]<.0004
    print("absolute angular errors",diffs)
print("CAP finite walls and relative signs pass")
