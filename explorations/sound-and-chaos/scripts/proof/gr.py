# Gubser-Rocha (n=2), triple-trace-type condition beta=alpha^2/(2 sqrt3). Renormalised functional:
#  C0=d{ q_h/b_h^d + int [X/(n q)+(d-u) q] b^(-d-1) db }
import mpmath as mp
mp.mp.dps=30
NG=36
from gl import gl
xs,ws=gl(NG)
I=lambda g,a,b:(b-a)*mp.fsum(w*g(a+(b-a)*x) for x,w in zip(xs,ws))
n,d=2,3; s3=mp.sqrt(3)
U=lambda p:-6*mp.cosh(p/s3); K=lambda p:mp.exp(-p/s3)
def run(a):
    a=mp.mpf(a); bh=(1+a)**(-mp.mpf(3)/4); Q2=3*a*(1+a)**3; al=s3*a/2; be=al**2/(2*s3)
    C00=3*(1+a)**mp.mpf('1.5')*(1+a)**1  # placeholder, overwritten below
    def p(b):  # solve p^4/(1-p)=(a b)^4
        y=(a*b)**4
        x=a*b*(1-a*b/4) if a*b<1.5 else 1-1/y
        for _ in range(60):
            dx=(x**4-y*(1-x))/(4*x**3+y); x-=dx
            if abs(dx)<mp.mpf(10)**-29: break
        return x
    ph=lambda b:-s3/2*mp.log(1-p(b))
    def ef(b): P=p(b); return 2*s3*P/(4-3*P)
    phb=lambda b:ef(b)/b
    q=lambda b:(4-3*p(b))/(4*(1-p(b))**mp.mpf('.75'))
    f=lambda b:1-((1+a)*p(b)/a)**3
    H=1+a; gam=3*mp.sqrt(1+a); Ch=gam/bh**2; C0ex=H*Ch
    J=1+a/4; del_=12/(4+a)
    Pb=lambda b:1/(b*(1/p(b)+1/(4*(1-p(b)))))
    eb=lambda b:2*s3*4/(4-3*p(b))**2*Pb(b)
    r=lambda b:q(b)*f(b)/b**3
    eLe=lambda b:2*C0ex*(2*p(b)/(4-3*p(b))**2+6*p(b)**2/(4-3*p(b))**3)*Pb(b)
    def C0(ph1,ph1b):
        def g(b):
            lq=I(lambda x:x*ph1b(x)**2,0,b)/4; u=b*b*ph1b(b)**2/4; F=ph1(b); X=U(F)+Q2*b**4*K(F)/2
            return (X*mp.exp(-lq)/2+(3-u)*mp.exp(lq))/b**4
        qh=mp.exp(I(lambda x:x*ph1b(x)**2,0,bh)/4)
        return 3*(qh/bh**3+I(g,mp.mpf(0),bh))
    print(f'a={mp.nstr(a,4)}: C0 exact {mp.nstr(C0ex,14)}  functional-exact {mp.nstr(C0(ph,phb)-C0ex,3)}  q_h err {mp.nstr(gam*bh/q(bh)-del_,3)}')
    h=mp.mpf('2e-4')*bh
    def der(path):
        v=[C0(*path(j*h)) for j in (-2,-1,0,1,2)]
        return (v[0]-8*v[1]+8*v[3]-v[4])/(12*h),(-v[0]+16*v[1]-30*v[2]+16*v[3]-v[4])/(12*h*h)
    fb=lambda b:-3*((1+a)/a)**3*p(b)**2*Pb(b)
    T={'1-b^2/bh^2':(lambda b:1-(b/bh)**2,lambda b:-2*b/bh**2),'1 (dilation)':(lambda b:mp.mpf(1),lambda b:mp.mpf(0)),
       'cos(3b)':(lambda b:mp.cos(3*b),lambda b:-3*mp.sin(3*b))}
    for nm,(et,etb) in T.items():
        en=I(lambda b:et(b)**2*eLe(b)+b*r(b)*ef(b)**2*etb(b)**2,mp.mpf(0),bh)
        rep=lambda t:(lambda b:ph(b*(1+t*et(b))),lambda b:phb(b*(1+t*et(b)))*(1+t*et(b)+b*t*etb(b)))
        lin=lambda t:(lambda b:ph(b)+t*et(b)*ef(b),lambda b:phb(b)+t*(etb(b)*ef(b)+et(b)*eb(b)))
        d1,d2=der(rep); l1,l2=der(lin)
        print(f'  {nm:13s} E={mp.nstr(en,13)} | bc-preserving path: C0\'={mp.nstr(d1,3)}, (n/d)C0\'\'-E={mp.nstr(d2*2/3-en,3)} | straight path: (n/d)C0\'\'-E={mp.nstr(l2*2/3-en,8)} predicted -(2/3)al*be={mp.nstr(-2*al*be/3,8)}')
    # sqrt f trial: E from (10); compare closed form
    E=mp.quad(lambda b:f(b)*eLe(b)+(b*r(b)*ef(b)**2*fb(b)**2/(4*f(b)) if b<bh else 0),mp.linspace(0,bh,4))
    print('  sqrt f: E/C_h',mp.nstr(E/Ch,14),' 3a^2/(4(4+a)) =',mp.nstr(3*a*a/(4*(4+a)),14),' nH.. formula',mp.nstr(2*(H+del_/2-mp.mpf(5)/2*J),14))
    # direct sqrt f second variation via functional (Gauss after b=bh(1-x^2) )
    def C0s(t):
        et=lambda b:mp.sqrt(abs(f(b))); etb=lambda b:fb(b)/(2*mp.sqrt(abs(f(b))))
        B=lambda x:bh*(1-x*x)
        PH=lambda b:ph(b*(1+t*et(b))); PB=lambda b:phb(b*(1+t*et(b)))*(1+t*et(b)+b*t*etb(b))
        lq=lambda x0:I(lambda x:B(x)*PB(B(x))**2*2*bh*x,x0,mp.mpf(1))/4
        def g(x):
            b=B(x); l=lq(x); u=b*b*PB(b)**2/4; F=PH(b); X=U(F)+Q2*b**4*K(F)/2
            return (X*mp.exp(-l)/2+(3-u)*mp.exp(l))/b**4*2*bh*x
        return 3*(mp.exp(lq(mp.mpf(0)))/bh**3+I(g,mp.mpf(0),mp.mpf(1)))
    h2=mp.mpf('1e-3'); v=[C0s(j*h2) for j in (-2,-1,0,1,2)]
    print('  sqrt f: (n/d)C0\'\'/C_h from the functional',mp.nstr((-v[0]+16*v[1]-30*v[2]+16*v[3]-v[4])/(12*h2*h2)*2/3/Ch,10),' C0\'',mp.nstr((v[0]-8*v[1]+8*v[3]-v[4])/(12*h2),3))
run('.5'); run('3')
