"""Two optimised shear readings and the stable area ceiling in n=2.

Notation as in the manuscript. The Gubser-Rocha variable t equals
((1+a)p/a) and the other models use b. Numerical illustration only.
"""
from pathlib import Path
import csv
from math import expm1,log,sqrt,exp
from scipy.integrate import quad
from scipy.optimize import brentq

def integral(fn,x,y):
    return quad(fn,x,y,epsabs=2e-12,epsrel=2e-12)[0]

def time(x,l=0.,c=0.):
    # Set X=u^3 to remove the reference singularity. Above the bend
    # use Y^(1/3) instead, so c=0 also has a regular limit.
    A=1+l
    z=min(c,x)**(1/3)
    value=integral(lambda u: 1/(1-u**3),0,z)
    if x>c:
        value+=integral(lambda u:1/(A-l*c-u**3),z,(A*x-l*c)**(1/3))
    return value

def fit(x1,x2,t1,t2):
    s1,s2=time(x1),time(x2)
    assert 0<(t2-t1)/(s2-s1)<t1/s1<1
    def bend(l):
        v=brentq(lambda y:time(x1,l,y**3)-t1,0,x1**(1/3),xtol=1e-14)
        return v**3
    def err(l):return time(x2,l,bend(l))-t2
    left=((s1/t1)**1.5-1.)*(1+1e-9)
    right=2+2*left
    for _ in range(40):
        if err(right)<0:break
        right=2*right
    l=brentq(err,left,right,xtol=1.e-13)
    c=bend(l)
    assert max(abs(time(x,l,c)-t) for x,t in [(x1,t1),(x2,t2)])<1e-10
    return l,c

def examples():
    for a in [.1,1.,3.,5.]:
        def rate(t):return 3*t*t/((1-t**3)*(1-a*t/(1+a)))
        def optical(t):return 1/((1-t**3)*sqrt(1-a*t/(1+a)))
        yield 'GR',a,rate,optical,(1+a)**.75
    for a in [.1,1.,2.]:
        def optical(b):return (1+a)**(1/3)/(1-(1+a)*b**3+a*b**4)
        def rate(b):return 3*(1+a)**(2/3)*b*b*optical(b)
        yield 'RN',a,rate,optical,1+a
    C0=20021/7928+3
    M=C0/3
    def optical(b):
        F=1-C0*(b**3/3-.003*b**5)+b**4-1.06*b**6/6+.015*b**8/8
        return M**(1/3)*(1-.015*b*b)/F
    def rate(b):return 3*M**(2/3)*b*b*optical(b)
    yield 'Both shear twins',0,rate,optical,M

def gap(x1,x2,l,c):
    h=1-x2
    s1=-log(1-x1)
    length=-log(h)-s1
    g=length/expm1(length)
    return l*c*h/(h+2/3+max(0,s1-g))

def stronger(x1,x2,l,c):
    # Pointwise secant version, using only the time equality on the bin.
    s1,s2=-log(1-x1),-log(1-x2)
    def pieces(s):
        h=1-s
        diff=-log(h)-s1
        g=diff/expm1(diff) if diff else 1.
        r=h/(h+2/3+max(0,s1-g))
        Z=s+l*(s-c)
        w=(s-x1)*Z**(-5/3)/h/(1-x1+r*x1)
        return w,w*r
    m0,m1=[integral(lambda s:pieces(s)[i],x1,x2) for i in (0,1)]
    gain=l*c*m1/m0
    assert gain>gap(x1,x2,l,c)
    return gain

def two_limits(x1,x2,t1,t2):
    """Fit max(X,N P_t) from the two measured times.
    Solve for the bend using the first time. The variable r is X at
    the bend. The inverse-volume primitive removes the integrable pole.
    """
    s1,s2=-log(1-x1),-log(1-x2)
    x0max=brentq(lambda r:time(r)-t1,0,x1,xtol=1e-14)
    def zero(t):return -expm1((1+t)*log(1-2*t/3))
    tmax=brentq(lambda t:zero(t)-x0max,0,1.499999,xtol=1e-14)
    def fitone(t):
        if t>=tmax:return 0.,0.,0.
        H=1+t
        K=1-2*t/3
        def V(s):return -expm1(-s/H-log(K))
        start=zero(t)
        def first(r):
            if r<=start:return time(start)
            u=V(-log(1-r))
            return time(r)+H*(u/r)**(2/3)*(time(V(s1))-time(max(0,u)))
        if t==0:
            y=(time(x1)/t1)**1.5
            return (time(x2)-time(x1))*y**(-2/3),y,0.
        r=brentq(lambda r:first(r)-t1,start,x1,xtol=1e-14)
        y=r/V(-log(1-r))
        return H*y**(-2/3)*(time(V(s2))-time(V(s1))),y,r
    t=brentq(lambda t:fitone(t)[0]-(t2-t1),0.,tmax,xtol=1e-14)
    dt,y,r=fitone(t)
    K=1-2*t/3
    N=y/K
    def B(s):return N*(K-exp(-s/(1+t)))
    # Independent quadrature in s on each active segment.
    sr=-log(1-r)
    A=time(r)+integral(lambda s:B(s)**(-2/3)/3,sr,s1)
    D=integral(lambda s:B(s)**(-2/3)/3,s1,s2)
    assert 0<t<tmax and 0<r<x1 and abs(B(sr)-r)<1e-11
    assert max(abs(A-t1),abs(dt-D),abs(D+t1-t2))<2e-11
    assert abs((1+t)*(1-5*t/(3*(1+t)))-K)<1e-12
    return [t,N,r,y**(-2/3)]

def main():
    rows=[]
    for name,a,rate,optical,Y in examples():
        def read(x):
            t=brentq(lambda t:integral(rate,0,t)+log(1-x),0.,.999,xtol=1e-14)
            return integral(optical,0,t)
        for x1,x2 in [(.3,.7),(.3,.93),(.1,.45)]:
            t1,t2=read(x1),read(x2)
            l,c=fit(x1,x2,t1,t2)
            z=1+l*(1-c)
            lower=gap(x1,x2,l,c)
            cap=z**(-2/3)
            stable=(z+lower)**(-2/3)
            truth=Y**(-2/3)
            # We assume the two branches and GR have the form positivity
            # proved in the papers. RN saturates the stability trial.
            assert 0<lower<Y-z and truth<stable<cap<1
            mean=stronger(x1,x2,l,c)
            refined=(z+mean)**(-2/3)
            assert truth<refined<stable
            rows.append([name,a,x1,x2,t1,t2,l,c,lower,cap,stable,truth,mean,refined])
            extra=two_limits(x1,x2,t1,t2)
            if name=='RN': actual=4*a/(3-a)
            elif name=='GR': actual=a
            else: actual=3/(20021/7928)
            assert extra[0]<actual and truth<extra[-1]<refined
            rows[-1].extend(extra+[actual])
            if x2==.7:print(*rows[-1])
    # Mohsenvand arXiv:2612.01537v2 Fig. 53. Two mock readings only.
    # No stable charged realisation of these two readings is assumed.
    def mock(x):return integral(lambda z:1/((1-z**3)*(1+.8*z**6)**(2/3)),0,x**(1/3))
    x1,x2=.3,.93
    t1,t2=mock(x1),mock(x2)
    l,c=fit(x1,x2,t1,t2)
    assert abs(l-.58886280092)<1e-9
    z=1+l*(1-c)
    lower=gap(x1,x2,l,c)
    mean=stronger(x1,x2,l,c)
    rows.append(['Fig 53 mock only',.8,x1,x2,t1,t2,l,c,lower,z**(-2/3),(z+lower)**(-2/3),1.8**(-2/3),mean,(z+mean)**(-2/3)])
    extra=two_limits(x1,x2,t1,t2)
    assert abs(extra[0]-.095950093297299)<1e-11
    assert abs(extra[-1]-.753981445808871)<1e-11
    rows[-1].extend(extra+[''])
    print(*rows[-1])
    with Path(__file__).with_suffix('.csv').open('w',newline='') as fh:
        w=csv.writer(fh,lineterminator='\n')
        w.writerow('model parameter X1 X2 tau1 tau2 slope_increment bend gap geometric_ceiling stable_ceiling true_area weighted_gap refined_ceiling charge_floor N crossover comparison_ceiling actual_charge_ratio'.split())
        w.writerows(rows)

if __name__=='__main__':
    main()
