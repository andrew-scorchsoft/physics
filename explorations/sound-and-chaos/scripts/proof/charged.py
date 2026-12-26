# Charged, two-scalar, fast fall-off exact background; chi general (not parallel to e), chi(b_h)!=0. n=2,3.
import mpmath as mp, sys
mp.mp.dps=60
NG=44
from gl import gl
xs,ws=gl(NG)
I=lambda g,a=0,b=1:(b-a)*mp.fsum(w*g(a+(b-a)*x) for x,w in zip(xs,ws))
def setup(n,k1,k2,k,Q):
    d=n+1; m=d; c=k2/k1**2
    lq=lambda b:(m*m*k1**2*b**(2*m)/(2*m)+4*m*m*k2**2*b**(4*m)/(4*m))/(2*n)
    q=lambda b:mp.exp(lq(b))
    u=lambda b:(m*m*k1**2*b**(2*m)+4*m*m*k2**2*b**(4*m))/(2*n)
    # C_b=-Q^2 b^(n-2)(1+k b^m) i.e. K=q(1+k b^m)
    S=lambda b:Q**2*((1-b**(n-1))/(n-1)+k*(1-b**(m+n-1))/(m+n-1))
    A0=I(lambda b:b**n/q(b)); A1=I(lambda b:S(b)*b**n/q(b)); Ch=(1-A1)/A0
    C=lambda b:Ch+S(b)
    f=lambda b:1-I(lambda x:C(x)*x**n/q(x),0,b)
    Kb=lambda b:q(b)*(1+k*b**m)
    XX=lambda b:n*q(b)*((u(b)-d)*q(b)*f(b)-C(b)*b**d)     # X/(q b^(n+2)) = n r_b
    r=lambda b:q(b)*f(b)/b**d
    rb=lambda b:XX(b)/(n*q(b)*b**(n+2))
    bs=lambda p1:(p1/k1)**(mp.mpf(1)/m)
    e2=lambda b:2*m*k2*b**(2*m); e2b=lambda b:4*m*m*k2*b**(2*m-1)
    g2=lambda b:q(b)*b**(n+2)*(rb(b)*e2(b)+r(b)*e2b(b))
    M=mp.mpf(3)
    def U(p1,p2):
        b=bs(p1); D=p2-c*p1**2
        return XX(b)-Q**2*b**(2*n)*Kb(b)/2+g2(b)*D+M*D*D/2
    K=lambda p1:Kb(bs(p1))
    X=lambda p1,p2,b:U(p1,p2)+Q**2*b**(2*n)*K(p1)/2
    phi=lambda b:(k1*b**m,k2*b**(2*m)); phb=lambda b:(m*k1*b**(m-1),2*m*k2*b**(2*m-1))
    e=lambda b:(m*k1*b**m,2*m*k2*b**(2*m)); eb=lambda b:(m*m*k1*b**(m-1),e2b(b))
    def C0(eps,ch,chb):
        def lqe(b): return I(lambda x:x*sum((a+eps*y)**2 for a,y in zip(phb(x),chb(x))),0,b)/(2*n)
        return d*(1+I(lambda b:(X(*[a+eps*y for a,y in zip(phi(b),ch(b))],b)*mp.exp(-lqe(b))/n+d)*b**(-d-1)))
    def E(ch,chb):
        def g(b):
            x=ch(b); y=chb(b); E1=e(b); E2=eb(b); p=phi(b); h=[p[0]*mp.mpf(10)**-7,p[0]*mp.mpf(10)**-7]
            F=lambda s:X(p[0]+s*x[0]*1,p[1]+s*x[1],b)
            sc=p[0]*mp.mpf(10)**-5/(abs(x[0])+abs(x[1]))
            H=(-F(2*sc)+16*F(sc)-30*F(0)+16*F(-sc)-F(-2*sc))/(12*sc**2)
            ex=E1[0]*x[0]+E1[1]*x[1]; ebx=E2[0]*x[0]+E2[1]*x[1]
            return b*r(b)*(y[0]**2+y[1]**2)+H/(q(b)*b**(n+2))-(rb(b)*ex**2+2*r(b)*ex*ebx)/n
        return I(g)
    print(f'n={n} Ch={mp.nstr(Ch,10)} C0={mp.nstr(C(0),10)} f(1)={mp.nstr(f(1),3)} scalar-eq1 residual:',
      [mp.nstr(mp.diff(lambda p:X(p,phi(b)[1],b),phi(b)[0])/(q(b)*b**(n+2))-mp.diff(lambda x:r(x)*e(x)[0],b),3) for b in (mp.mpf('.4'),mp.mpf('.8'))])
    print('  functional at background - C0 =',mp.nstr(C0(0,lambda b:(0,0),lambda b:(0,0))-C(0),3))
    T={'e (eta=1)':(e,eb),
       'transverse (0,b^m)':(lambda b:(mp.mpf(0),b**m),lambda b:(mp.mpf(0),m*b**(m-1))),
       '(b^m,0)':(lambda b:(b**m,mp.mpf(0)),lambda b:(m*b**(m-1),mp.mpf(0))),
       '(b^m cos3b, b^m(1-2b))':(lambda b:(b**m*mp.cos(3*b),b**m*(1-2*b)),lambda b:(m*b**(m-1)*mp.cos(3*b)-3*b**m*mp.sin(3*b),m*b**(m-1)-2*(m+1)*b**m))}
    h=mp.mpf('2e-4')
    for nm,(a,b_) in T.items():
        v=[C0(j*h,a,b_) for j in (-2,-1,0,1,2)]
        d1=(v[0]-8*v[1]+8*v[3]-v[4])/(12*h); d2=(-v[0]+16*v[1]-30*v[2]+16*v[3]-v[4])/(12*h*h); en=E(a,b_)
        print(f'  {nm:26s} C0\'={mp.nstr(d1,3):>10s}  (n/d)C0\'\'={mp.nstr(mp.mpf(n)/d*d2,14):>18s}  E={mp.nstr(en,14):>18s} ratio-1={mp.nstr(mp.mpf(n)/d*d2/en-1,3)}')
setup(2,mp.mpf('.5'),mp.mpf('.2'),mp.mpf('.7'),mp.mpf('1.2'))
setup(3,mp.mpf('.4'),mp.mpf('-.15'),mp.mpf('.5'),mp.mpf('1.1'))
