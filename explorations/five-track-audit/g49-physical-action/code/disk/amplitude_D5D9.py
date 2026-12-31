"""T-dual D5/D9 regulator.  One cyclic order w1 wb2 w3 wb4 at 0,x,1,oo (0<x<1).  a'=1.
s=-(k1+k2)^2 : x->0, D(-1)[D5]-D(-1)[D5] channel;  t=-(k2+k3)^2 : x->1, 3-3 [9-9] channel; s+t+u=0.
a=eps12 eps34 , b=eps14 eps32 , eps13 eps24=a-b.   N=x^-s (1-x)^-t , F=(pi/2K)^2 [* zero-mode factor].
PCOs on 1,3:  N[ u F (a/x+b/(1-x)) + sigma F'(a-b) ]                  (sigma=+-1 a priori unknown)
PCOs on 1,2:  N[ -s F/x (a/x + b/(1-x)) + sigma' (F/x)' a ]
Claim: they agree iff sigma=sigma'=+1, and both equal -(t a + s b) J, J=int N F/(x(1-x)) = pi int_0^oo dT x^-s (1-x)^-t Z(T)."""
from mpmath import *
mp.dps=20
K=ellipk;E=ellipe
F=lambda x:(pi/(2*K(x)))**2
Fp=lambda x:F(x)/x*(1-E(x)/((1-x)*K(x)))
def xT(T):
    # modulus x and 1-x from q=exp(-pi T)
    if T>=1:
        q=exp(-pi*T); x=16*q*nprod(lambda n:((1+q**(2*n))/(1+q**(2*n-1)))**8,[1,inf]) if q>mpf(10)**-25 else 16*q
        return x,1-x
    a,b=xT(1/T); return b,a
def J(s,t,Z=lambda T:1):
    f=lambda T:(lambda p:p[0]**(-s)*p[1]**(-t)*Z(T))(xT(T))
    return pi*quad(f,[0,.1,.25,.5,1,2,4,8,16,40])
s,t=mpf('-1.3'),mpf('-.4');u=-s-t
N=lambda x:x**(-s)*(1-x)**(-t)
pts=[0,.05,.3,.7,.95,1]
I=lambda g:quad(g,pts)
print("== picture independence at s,t=",s,t)
Ja=J(s,t); print("J (x) =",nstr(I(lambda x:N(x)*F(x)/(x*(1-x))),10),"  J (T) =",nstr(Ja,10))
for sg in (1,-1):
    a13=I(lambda x:N(x)*(u*F(x)/x+sg*Fp(x))); b13=I(lambda x:N(x)*(u*F(x)/(1-x)-sg*Fp(x)))
    a12=I(lambda x:N(x)*(-s*F(x)/x**2+sg*(Fp(x)/x-F(x)/x**2)))
    b12=I(lambda x:N(x)*(-s*F(x)/(x*(1-x))))
    print("sigma=%+d  PCO(1,3): a,b="%sg,nstr(a13,10),nstr(b13,10)," PCO(1,2): a,b=",nstr(a12,10),nstr(b12,10),"  -tJ,-sJ=",nstr(-t*Ja,10),nstr(-s*Ja,10))
print("== low energy, noncompact D3:  A -> a t/s + b = a (t-u)/(2s) + (b-a/2)")
for e in ('1e-2','1e-3','1e-4'):
    e=mpf(e);s0,t0=-e,-e*mpf('.6')
    # subtract the pole region analytically: T>8 -> x=16 exp(-pi T)
    f=lambda T:(lambda p:p[0]**(-s0)*p[1]**(-t0))(xT(T))
    j=pi*quad(f,[0,.1,.25,.5,1,2,4,8])+mpf(16)**(-s0)*exp(8*pi*s0)/(-s0)
    print(nstr(e,2)," A_a - t/s =",nstr(-t0*j-t0/s0,6)," A_b - 1 =",nstr(-s0*j-1,6))
print("== compact T^4 : Z=prod_i sum_n exp(-pi T h_i n^2), h_i=L_i^2/(4pi^2 a'), v=(4 pi^2 a')^2/V4")
hs=[mpf(1),mpf('1.7'),mpf('.8'),mpf('2.1')]; v=1/sqrt(fprod(hs))
th=lambda T,h:jtheta(3,0,exp(-pi*T*h)) if T*h>.05 else 1/sqrt(T*h)*jtheta(3,0,exp(-pi/(T*h)))
for e in ('1e-2','1e-3'):
    e=mpf(e);s0,t0=-e,-e*mpf('.6');u0=-s0-t0
    f=lambda T:(lambda p:p[0]**(-s0)*p[1]**(-t0))(xT(T))*fprod(th(T,h) for h in hs)
    c=mpf('.08')
    j=pi*quad(f,[c,.25,.5,1,2,4,8])+mpf(16)**(-s0)*exp(8*pi*s0)/(-s0)+v*mpf(16)**(-t0)*exp(pi*t0/c)/(-t0)
    Aa,Ab=-t0*j,-s0*j
    print(nstr(e,2)," contact_a =",nstr(Aa-(t0-u0)/(2*s0),8)," contact_b - s-exch(3-3) =",nstr(Ab-v*(s0-u0)/(2*t0),8),
      " predicted (-1/2+v, 1-v/2) =",nstr(-.5+v,8),nstr(1-v/2,8))
print("== separated D(-1)s: Z=exp(-pi T h): A_b = s/(s-h) = 1 + h/(s-h): contact +1 and heavy exchange; ->0 at s=0")
for h,s0 in ((mpf('.02'),mpf('-.01')),(mpf('.002'),mpf('-.001')),(mpf('.002'),mpf(0))):
    j=pi*quad(lambda T:(lambda p:p[0]**(-s0))(xT(T))*exp(-pi*T*h),[0,.1,.25,.5,1,2,4,8])+mpf(16)**(-s0)*exp(8*pi*(s0-h))/(h-s0)
    print(nstr(h,3),nstr(s0,3)," A_b=",nstr(-s0*j,8)," s/(s-h)=",nstr(s0/(s0-h),8))
