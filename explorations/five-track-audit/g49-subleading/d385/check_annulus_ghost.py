"""D385 compact annulus spin and superghost Ward component; no full vertical chain."""
import mpmath as mp
mp.mp.dps=60
SIG={2:-1,3:1,4:-1}
tol=mp.mpf('1e-48')

def exp_theta(n,z,t):
    # Fourier characteristic sum independent of jtheta implementation.
    tau=1j*t
    a,b={1:(mp.mpf('.5'),mp.mpf('.5')),2:(mp.mpf('.5'),0),
         3:(0,0),4:(0,mp.mpf('.5'))}[n]
    raw=mp.fsum(mp.exp(mp.pi*1j*tau*(k+a)**2+2*mp.pi*1j*(k+a)*(z+b)) for k in range(-24,25))
    return -raw if n==1 else raw

for t,x in [(mp.mpf('.8'),mp.mpc(0,'.085')),
            (mp.mpf('1.3'),mp.mpc(0,'.17')),
            (mp.mpf('.51'),mp.mpc(0,'.095'))]:
    q=mp.exp(-mp.pi*t)
    th=lambda n,z:mp.jtheta(n,mp.pi*z,q)
    thp=lambda n,z:mp.diff(lambda u:th(n,u),z)
    f=lambda z:thp(1,z)/th(1,z)
    K=th(1,x)**2*thp(1,0)**2
    assert abs(K)>mp.mpf('1e-6')
    def term(n,d):return SIG[n]*th(n,0)**3*th(n,x)*th(n,x-d)/th(n,d)
    def S(d):return mp.fsum(term(n,d) for n in SIG)
    def T(d):return mp.fsum(term(n,d)*thp(n,d)/th(n,d) for n in SIG)
    u=2*x; v=mp.mpf(0)
    p=mp.mpc('.15','.03')
    def L(n,p,d):return f(p-v)-f(p-v-d)-thp(n,d)/th(n,d)
    def P(p,d):return mp.fsum(term(n,d)*L(n,p,d) for n in SIG)
    assert abs(S(0))<tol
    assert abs(mp.diff(S,0))<tol
    assert abs(mp.diff(S,0,2)-2*K)<tol
    assert abs(mp.diff(T,0)+K)<tol
    assert abs(mp.diff(lambda d:P(p,d),0)-K)<tol
    d=mp.mpc('.06','.02')
    # independent Fourier summation check of spin numerator
    sf=mp.fsum(SIG[n]*exp_theta(n,0,t)**3*exp_theta(n,x,t)*
               exp_theta(n,x-d,t)/exp_theta(n,d,t) for n in SIG)
    assert abs(S(d)-sf)<tol
    closed=thp(1,0)/mp.pi*th(1,x)*th(1,x-d)*th(1,d)**2/(th(2,d)*th(3,d)*th(4,d))
    assert abs(S(d)-closed)<tol
    Ep=lambda v:th(1,v)/thp(1,0)
    for n in SIG:
        Sz=lambda v:th(n,v)/(th(n,0)*Ep(v))
        assert abs(Sz(x)*Sz(d-x)/Sz(d)-
                   (f(x)+f(d-x)-thp(n,d)/th(n,d)))<tol

    for n in SIG:
        assert abs(L(n,p,d)-L(n,p+d*0,d+1j*t))<tol
        assert abs(L(n,p+1j*t,d)-L(n,p,d))<tol
        # Actual neutral exponent pair from Abel-Schofield ghost determinant.
        E=lambda z:th(1,z)/thp(1,0)
        eps=mp.mpf('1e-20')
        # q_a=+1,q_v=-1; new +1 at p+eps, -1 at p
        a=d+v
        ratio=(E(p+eps-v)/E(p-v))*(E(p-a)/E(p+eps-a))*th(n,d)/th(n,d+eps)
        assert abs((ratio-1)/eps-L(n,p,d))<mp.mpf('1e-17')
    delta=mp.mpf('1e-16')
    assert abs(delta*P(d+delta,d)+S(d))<mp.mpf('1e-12')
    assert abs(delta*P(delta,d)-S(d))<mp.mpf('1e-12')
    # One-free normal displacement component has exact additional h.
    def tch(n,d):
        return SIG[n]*th(n,0)**2*th(n,x)**2*th(n,2*x-d)/th(n,d)
    Sch=lambda d:mp.fsum(tch(n,d) for n in SIG)
    Pch=lambda p,d:mp.fsum(tch(n,d)*L(n,p,d) for n in SIG)
    Lchi=th(1,x)**2*thp(1,0)*th(1,2*x)
    Cchi=thp(1,0)*(th(1,x)**2*thp(1,2*x)-2*th(1,x)*thp(1,x)*th(1,2*x))
    assert abs(Sch(0))<tol
    assert abs(mp.diff(Sch,0)+Lchi)<tol
    assert abs(Pch(p,0))<tol
    assert abs(mp.diff(lambda d:Pch(p,d),0)+Cchi)<tol
    # both free matter PCO branch
    def SS(s,t0):return mp.fsum(SIG[n]*th(n,0)**3*th(n,x)*th(n,x+s-t0)/th(n,s+t0) for n in SIG)
    assert abs(mp.diff(lambda s:SS(s,0),0,2)-2*K)<tol
    assert abs(mp.diff(lambda t0:SS(0,t0),0,2)-2*K)<tol
    assert abs(mp.diff(lambda s:mp.diff(lambda t0:SS(s,t0),0),0))<tol
    def PP(p,s,t0):
        def tt(n):
            score=f(p-u)+f(p-v)-f(p-u-s)-f(p-v-t0)-thp(n,s+t0)/th(n,s+t0)
            return SIG[n]*th(n,0)**3*th(n,x)*th(n,x+s-t0)/th(n,s+t0)*score
        return mp.fsum(tt(n) for n in SIG)
    assert abs(mp.diff(lambda s:PP(p,s,0),0)-K)<tol
    assert abs(mp.diff(lambda t0:PP(p,0,t0),0)-K)<tol
    assert abs(mp.diff(lambda s:PP(p,s,-s),0))<tol
    assert abs(mp.diff(lambda s:PP(p,s,-s),0,2))<tol
    print('fixture t,x=', t, x, 'K=', mp.nstr(K,18), 'S(d)=', mp.nstr(S(d),12),
          'P(d)=', mp.nstr(P(p,d),12))
print('D385 compact one-free/two-free matter PCO annulus ghost response: PASS')
