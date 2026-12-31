"""Independent check of twist correlator, excited-twist correlator and picture independence.
Boundary order x1<x2<x3<x4: (1,2) N(D9), (2,3) D(D5), (3,4) N, (4,1) D; both D segments at same point.
g(z,w)=<-dX dX>/<..> = w(z)w(w)[P/(z-w)^2 + A],  A from int_{x1}^{x2} dz g =0."""
from mpmath import *
mp.dps=25
F=lambda x: hyp2f1(.5,.5,1,x)
def Q(z,x): return (z-x[0])*(z-x[1])*(z-x[2])*(z-x[3])
def P(z,w,x): return ((z-x[0])*(z-x[1])*(w-x[2])*(w-x[3])+(z-x[2])*(z-x[3])*(w-x[0])*(w-x[1]))/2
def om(z,x):  # single phase dropped: constant on the segment
    return 1/sqrt(abs(Q(z,x)))
def A(x,w):
    # z=m-r cos th: dz/sqrt((z-x1)(x2-z)) = d th
    m=(x[0]+x[1])/2; r=(x[1]-x[0])/2
    rest=lambda z: 1/sqrt((x[2]-z)*(x[3]-z))
    sub=lambda h: quad(lambda th: h(m-r*cos(th))*rest(m-r*cos(th)),[0,pi/2,pi])
    return -sub(lambda z: P(z,w,x)/(z-w)**2)/sub(lambda z: mpf(1))
def Z1(x):
    c=(x[1]-x[0])*(x[3]-x[2])/((x[2]-x[0])*(x[3]-x[1]))
    d=lambda i,j:x[j]-x[i]
    return (d(0,1)*d(2,3)*d(0,3)*d(1,2)/(d(0,2)*d(1,3)))**(-mpf(1)/8)*F(c)**(-.5)
def C(x):
    d=lambda i,j:x[j]-x[i]
    return Z1(x)**4*sqrt(d(0,1)*d(2,3))/sqrt(d(0,2)*d(0,3)*d(1,2)*d(1,3))
for x in ([0,mpf('.3'),1,mpf('2.7')],[0,mpf('1.1'),mpf('1.5'),mpf(4)],[mpf(-1),mpf('.2'),mpf('2.2'),mpf(3)]):
    x=[mpf(a) for a in x]
    a1=A(x,mpf('9.3')); a2=A(x,mpc(0.3,2.1))
    # stress tensor residue at x2: T=(1/2)lim(g-1/(z-w)^2); residue gives d ln Z1/dx2
    T=lambda z:(lambda h: (taylor(lambda e: P(z+e,z,x)/sqrt(Q(z+e,x)/Q(z,x))/Q(z,x),0,2)[2]+a1/Q(z,x))/2)(0)
    # residue via contour
    R=0.05
    res=quad(lambda th: T(x[1]+R*expj(th))*R*expj(th),[0,pi,2*pi])/(2*pi)
    h=quad(lambda th: T(x[1]+R*expj(th))*(R*expj(th))**2,[0,pi,2*pi])/(2*pi)
    dl=diff(lambda e: log(Z1([x[0],x[1]+e,x[2],x[3]])),0)
    # excited twist: strip (z-x2)^(-1/2)(w-x4)^(-1/2) from g
    z,w=x[1],x[3]
    g24=(P(z,w,x)/(z-w)**2+a1)/sqrt(abs((z-x[0])*(z-x[2])*(z-x[3])*(w-x[0])*(w-x[1])*(w-x[2])))
    lhs=2*g24*Z1(x)**4/sqrt((x[2]-x[0])*(x[3]-x[1]))
    rhs=diff(lambda e:(x[2]-x[1]-e)*C([x[0],x[1]+e,x[2],x[3]]),0)/(x[3]-x[2])
    print("A const in w:",nstr(a1,10),nstr(a2,10),"| h:",nstr(h.real,8)," dlnZ:",nstr(res.real,10),nstr(dl,10),"| excited vs Ward:",nstr(lhs,10),nstr(rhs,10))
# amplitude, component (1+2+3-4-): pictures (-1,-1,0,0) vs (-1,0,-1,0) with x4->inf, a'=1
def comp(s,t):
    u=-s-t
    base=lambda x: x**(-s)*(1-x)**(-t)
    x4=mpf(10)**6
    I0=-s*quad(lambda x: base(x)/(x*(1-x))*F(x)**-2,[0,1e-6,1e-3,.1,.5,.9,.999,1-mpf(10)**-8,1-mpf(10)**-27])
    # second: phi x13^-1 ghosts x13 x14 x34 : [2k2.k4/x24 C + (1/x43) d2(x23 C)] X
    def Cx(x): return sqrt(x)/sqrt(1-x)*(x*(1-x))**-.5*F(x)**-2   # x4 powers stripped
    # signed x_ij=x_i-x_j: x24=-x4, x43=+x4, x23=-(1-x) so x23 C=-F^-2; 2k2.k4=-u
    dF=lambda x: -2*F(x)**-3*hyp2f1(1.5,1.5,2,x)/4
    I1=quad(lambda x:(u*Cx(x)-dF(x))*base(x),[0,1e-6,1e-3,.1,.5,.9,.999,1-mpf(10)**-8,1-mpf(10)**-27])
    return I0,I1
mp.dps=30
for s,t in ((-1.3,-.8),(-.6,-1.7),(-2.2,-.5)): print("pictures s,t=",s,t,[nstr(v,9) for v in comp(s,t)])
