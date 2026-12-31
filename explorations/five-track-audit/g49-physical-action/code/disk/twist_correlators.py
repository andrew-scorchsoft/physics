"""Four-twist functions from the Green function on the double cover, NOT from SWY's formula.
Boundary: ops at 0,x,1,oo ; (0,x) and (1,oo) are D3 (Neumann) segments, (x,1),(oo,0) are D(-1) (Dirichlet).
g(z,w)=<i dX i dX s sb s sb>/<s sb s sb> = (a'/2) om(z)om(w)[P(z,w)/(z-w)^2 + A],  om=[z(z-x)(z-1)]^(-1/2).
A is fixed by int_0^x dz g(z,w)=0 (X is the same on the two Dirichlet segments).  a'=1 below."""
from mpmath import *
mp.dps=25
def P(z,w,x): a2=-(1+x);a1=x; return z*w*(z+w)/2+a2*z*w+a1*(z+w)/2
def A_num(x,w=mpf(3)):
    # z=x sin^2(t):  om dz = 2 dt/sqrt(1-x sin^2 t)
    m=lambda t:2/sqrt(1-x*sin(t)**2)
    return -quad(lambda t:m(t)*P(x*sin(t)**2,w,x)/(x*sin(t)**2-w)**2,[0,pi/2])/quad(m,[0,pi/2])
K=lambda x:ellipk(x); E=lambda x:ellipe(x)
F=lambda x:(pi/(2*K(x)))**2
print("1. period constant A: independent of w, and closed form A=(E/K-1)/2")
for x in [mpf('.1'),mpf('.37'),mpf('.8')]:
    print(nstr(x,3),[nstr(A_num(x,w),15) for w in (3,-2,mpf('1.5'))],nstr((E(x)/K(x)-1)/2,15))
A=lambda x:(E(x)/K(x)-1)/2
print("2. quantum partition function from <T>: d ln Z/dx = residue at z=x ; compare K^-1/2 [x(1-x)]^-1/8")
def dlnZ(x):
    # T = -(1/a') dX dX = (1/a') i dX i dX ; <T>=lim (g-(1/2)/(z-w)^2)
    def T(z):
        # om(z)om(w)P/(z-w)^2 - 1/(z-w)^2 as w->z, plus A/p ; with p=z(z-x)(z-1)
        p=z*(z-x)*(z-1);p1=3*z*z-2*(1+x)*z+x;p2=6*z-2*(1+x)
        # expansion: P(z,w)/sqrt(p(z)p(w)) = 1 + eps^2 c, w=z+eps
        # P(z,z+e)=p+e p'/2+ e^2 (z/2+a2*0) ; sqrt(p(w)/p)=1+e p'/2p+e^2(p''/4p-p'^2/8p^2)
        P2=z/2
        r1=p1/(2*p); r2=p2/(4*p)-p1**2/(8*p**2)
        c=P2/p - r1*r1 - r2 + r1**2
        return (c+A(x)/p)/2
    return quad(lambda t:T(x+mpf('.05')*expj(t))*mpf('.05')*expj(t),[0,pi,2*pi])/(2*pi)
for x in [mpf('.2'),mpf('.5'),mpf('.77')]:
    print(nstr(x,3),nstr(dlnZ(x),12),nstr(diff(lambda y:-log(K(y))/2-log(y*(1-y))/8,x),12))
print("3. excited twists. |norm. integrand| = (4/a')|<tau tau>| / <DDDD> with 4 dims and S-corr included")
# tau at 0 and 1 : z^{1/2}(w-1)^{1/2} g -> (1/2)(x/2+A)/sqrt(x(1-x)) ;  S_a S^b S_c S^d = 1 ; <Delta^4>=[x(1-x)]^{-1/2}F
c13=lambda x:4*(x/2+A(x))/2/sqrt(x*(1-x))*F(x)/sqrt(x*(1-x))
# tau at 0 and x : P(0,x)/(x^2)=1/2 ; -> (1/2)(1/2+A)/ (sqrt(x) sqrt(x(1-x))) ; S_a S_b S^c S^d ~ x^{-1/2}(1)
c12=lambda x:4*(mpf(1)/2+A(x))/2/(sqrt(x)*sqrt(x*(1-x)))*F(x)/sqrt(x*(1-x))/sqrt(x)
swy=lambda x:F(x)/x*(1-E(x)/((1-x)*K(x)))
for x in [mpf('.05'),mpf('.3'),mpf('.6'),mpf('.95')]:
    print(nstr(x,3)," 13:",nstr(c13(x),13)," -F':",nstr(-diff(F,x),13)," -SWY:",nstr(-swy(x),13),
          "| 12:",nstr(c12(x),13)," -(F/x)':",nstr(-diff(lambda y:F(y)/y,x),13))
print("4. classical (separation / winding) part, h=d^2/(4 pi^2 a'):  i dX_cl = c om, 2|int_0^x dX_cl|=d")
qn=lambda x:exp(-pi*K(1-x)/K(x))
for d in [mpf(2),mpf(7)]:
  for x in [mpf('.2'),mpf('.7')]:
    h=d*d/(4*pi*pi); I0=2*K(x); c=d/(2*I0)   # int_0^x om = 2K(x)
    # om residue factors at 0 and 1: 1/sqrt(x), 1/sqrt(1-x); (i dX)^2=-(dX)^2
    # only ONE direction carries d -> factor 1 not 4 ; sum over mu of T_mumu
    Fd=lambda y:F(y)*qn(y)**h
    tot=(-(c13(x)) + (1/mpf(1))*c*c/sqrt(x*(1-x))*F(x)/sqrt(x*(1-x)))*qn(x)**h
    print(nstr(d,3),nstr(x,3),"quantum+classical:",nstr(tot,13)," F_d':",nstr(diff(Fd,x),13))
print("5. int_0^1 F' dx = F(1)-F(0): F(1-1e-20) =",nstr(F(1-mpf(10)**-20),6),"(1/log^2 tail) ; F(0)=1  => -1 exactly (noncompact)")
