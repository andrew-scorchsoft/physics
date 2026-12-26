# Fast fall-off charged two-scalar background, n=2: second variation of C0 along sqrt(f) e vs v_B, J, H.
import mpmath as mp
from functools import lru_cache
from gl import gl
mp.mp.dps=30; xs,ws=gl(26)
I=lambda g,a,b:(b-a)*mp.fsum(w*g(a+(b-a)*x) for x,w in zip(xs,ws))
n,d,m=2,3,3
def run(k1,k2,k,Q):
    c=k2/k1**2
    lq=lambda b:(k1**2*m*b**(2*m)/2+k2**2*m*b**(4*m))/(2*n); q=lambda b:mp.exp(lq(b))
    u=lambda b:(m*m*k1**2*b**(2*m)+4*m*m*k2**2*b**(4*m))/(2*n)
    S=lambda b:Q**2*((1-b)+k*(1-b**4)/4)
    Ch=(1-I(lambda b:S(b)*b**n/q(b),0,mp.mpf(1)))/I(lambda b:b**n/q(b),0,mp.mpf(1)); C=lambda b:Ch+S(b)
    f=lru_cache(None)(lambda b:1-I(lambda x:C(x)*x**n/q(x),0,b))
    Kb=lambda b:q(b)*(1+k*b**m); XX=lambda b:n*q(b)*((u(b)-d)*q(b)*f(b)-C(b)*b**d)
    def g2(b): r=q(b)*f(b)/b**d; return XX(b)/n*2*m*k2*b**(2*m)+q(b)*b**(n+2)*r*4*m*m*k2*b**(2*m-1)
    def X(p1,p2,b): B=(p1/k1)**(mp.mpf(1)/m); D=p2-c*p1**2; return XX(B)+Q**2*Kb(B)*(b**4-B**4)/2+g2(B)*D+mp.mpf(1.5)*D*D
    def C0(t):
        def PB(b): s=mp.sqrt(f(b)); sb=-C(b)*b**n/q(b)/(2*s); return ((m*k1*b**(m-1))*(1+t*m*s)+t*sb*m*k1*b**m, 2*m*k2*b**(2*m-1)*(1+2*m*t*s)+t*sb*2*m*k2*b**(2*m))
        PBc=lru_cache(None)(lambda x:sum(v*v for v in PB(1-x*x)))
        def g(x):
            b=1-x*x; s=mp.sqrt(f(b)); l=I(lambda y:(1-y*y)*PBc(y)*2*y,x,mp.mpf(1))/(2*n)
            return (X(k1*b**m*(1+t*m*s),k2*b**(2*m)*(1+2*m*t*s),b)*mp.exp(-l)/n+d)*b**(-d-1)*2*x
        return d*(1+I(g,mp.mpf(0),mp.mpf(1)))
    h=mp.mpf('5e-4'); v=[C0(j*h) for j in (-2,-1,0,1,2)]
    E=mp.mpf(n)/d*(-v[0]+16*v[1]-30*v[2]+16*v[3]-v[4])/(12*h*h)
    H=C(mp.mpf(0))/Ch; J=I(lambda b:C(b)**2*b**n/q(b),0,mp.mpf(1))/Ch; dl=Ch/q(mp.mpf(1))
    print('H',mp.nstr(H,8),'J',mp.nstr(J,8),'2n vB^2',mp.nstr(dl,12),' (3n-1)J-2(n-1)H+2E/(n C_h) =',mp.nstr((3*n-1)*J-2*(n-1)*H+2*E/(n*Ch),12),' F/s=E/C_h=',mp.nstr(E/Ch,8),' C0\'',mp.nstr((v[0]-8*v[1]+8*v[3]-v[4])/(12*h),3))
run(mp.mpf('.5'),mp.mpf('.2'),mp.mpf('.7'),mp.mpf('1.2'))
run(mp.mpf('.3'),mp.mpf('.05'),mp.mpf('-.6'),mp.mpf('1.4'))
