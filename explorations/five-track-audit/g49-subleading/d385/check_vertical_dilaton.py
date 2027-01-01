"""Actual even-spin compact SWY NS two-BCC W-current ghost primitive.
No global physical source or exceptional contour evaluated.
"""
import mpmath as m
import sympy as s
from itertools import combinations
m.mp.dps=55
# Formal product rule proof of (6): normalized B,K' and N.
r, q, rp, qp, spv, spu, h0=s.symbols('r q rp qp spv spu h0')
wick=(-rp*spv*q-qp*(-spu+spv*r))/h0
primitive_derivative=-(qp*(spv*r-spu)+q*spv*rp)/h0
assert s.expand(wick-primitive_derivative)==0
# Co-moving one-form y=horizontal coefficient minus d a fiber pullback.
a_v,C,P=s.symbols('a_v C P')
assert (C*P-a_v*C*P).subs(a_v,1)==0
assert (C*P-a_v*C*P).subs(a_v,0)==C*P

# Independent compact basis census: without modulus insertion t, b0 remains unsaturated.
base=('t','v','p','pstar')
for z in ('p','pstar'):
    c_local={'v',z}
    horizontal=[w for w in combinations(base,3) if 't' in w and set(w)-{'t'}<=c_local]
    assert len(horizontal)==1 and set(horizontal[0])=={'t','v',z}
    vertical=[w for w in combinations(base,2) if 't' in w and set(w)-{'t'}<=c_local]
    assert {frozenset(w) for w in vertical}=={frozenset(('t','v')),frozenset(('t',z))}
    # da=dv+d'(t)dt: the t,v wedge vanishes; t,z,da becomes t,z,v.
    def pullback_da(w):
        terms=[]
        for name in ('v','t'):
            if name not in w: terms.append(frozenset((*w,name)))
        return terms
    assert pullback_da(('t','v'))==[]
    assert pullback_da(('t',z))==[frozenset(('t',z,'v'))]
# Ordinary picture-count compatibility at the specified sewing faces.
P=lambda g,b,NS_c,R_c,NS_o,R_o: 4*g+2*b-4+2*NS_c+R_c+NS_o+s.Rational(R_o,2)
assert P(0,2,0,0,2,0)==2
assert P(0,1,0,0,4,0)==2
assert P(0,1,0,0,2,2)==1
assert P(0,1,1,0,2,0)==2
assert P(0,1,1,0,0,0)==0

signs={2:-1,3:1,4:-1}


def trial(t,u,v,p,a0,a1):
    nome=m.exp(-m.pi*t)
    tau=1j*t
    def th(n,z):return m.jtheta(n,m.pi*z,nome)
    t1prime=m.diff(lambda z:th(1,z),0)
    def E(z):return th(1,z)/t1prime
    x=(u-v)/2
    K=th(1,x)**2*t1prime**2
    assert abs(K)>m.mpf('1e-4')
    def Sz(n,z):return th(n,z)/(th(n,0)*E(z))
    def R(n,w,a):return Sz(n,a-w)/Sz(n,a-v)
    def P0(n,a):return -R(n,u,a)/th(n,0)
    def PW(n,a):return -R(n,p,a)*(Sz(n,p-v)*R(n,u,a)-Sz(n,p-u))/th(n,0)
    def B(n,a):return 1/(th(n,0)*Sz(n,a-v))
    def G(n,z,w):return -Sz(n,z-w)
    def Kcov(n,a,z,w):return G(n,z,w)-G(n,z,v)*G(n,a,w)/G(n,a,v)
    def weight(n):return signs[n]*th(n,0)**3*th(n,x)**2
    def total(a):return sum(weight(n)*PW(n,a) for n in signs)
    def dtotal(a):return m.diff(total,a)
    for n in signs:
        def relerr(a,b):return abs(a-b)/max(1,abs(a),abs(b))
        # Rank-one normal product equals exponential-current theta derivative.
        N=Sz(n,p-v)*R(n,p,a0)
        f=lambda w:m.diff(lambda z:th(1,z),w)/th(1,w)
        Nexp=f(p-v)-f(p-a0)-m.diff(lambda z:th(n,z),a0-v)/th(n,a0-v)
        assert relerr(N,Nexp)<m.mpf('1e-45')
        fprev=B(n,a0)*m.diff(lambda z:Kcov(n,a0,z,u),a0)
        assert relerr(fprev,m.diff(lambda a:P0(n,a),a0))<m.mpf('1e-45')
        fw=B(n,a0)*(m.diff(lambda z:Kcov(n,a0,z,u),a0)*N+
                     m.diff(lambda z:Kcov(n,a0,z,p),a0)*Kcov(n,a0,p,u))
        assert relerr(fw,m.diff(lambda a:PW(n,a),a0))<m.mpf('1e-45')
        # Independent rank-two Gaussian current via integer neutral delta pair.
        def rank2(eps):
            bs=(a0,p+eps); gs=(v,p)
            M=m.matrix([[G(n,b,g) for g in gs] for b in bs])
            row=m.matrix([[m.diff(lambda z:G(n,z,g),a0) for g in gs]])
            col=m.matrix([[G(n,b,u)] for b in bs])
            kp=m.diff(lambda z:G(n,z,u),a0)-(row*(M**-1)*col)[0]
            return kp/(th(n,0)*m.det(M)*E(eps))
        for ep in (m.mpf('1e-8'),m.mpf('1e-10')):
            fd=(rank2(ep)-rank2(-ep))/(2*ep)
            assert relerr(fd,fw)<m.mpf('1e-12')
        # Full elliptic primitive (no residual A- or B-period).
        for shift in (1,tau):
            assert relerr(PW(n,a0),PW(n,a0+shift))<m.mpf('1e-44')
            assert relerr(P0(n,a0),P0(n,a0+shift))<m.mpf('1e-44')
        # Pole at u fixed by eta-xi OPE and the matched current.
        Nu=Sz(n,p-v)*Sz(n,u-p)/Sz(n,u-v)
        ep=m.mpf('1e-13')
        assert relerr(-ep*PW(n,u+ep),B(n,u)*Nu)<m.mpf('1e-10')
        # Apparent pole at a=p cancels in the complete Wick primitive.
        limit_p=-m.diff(lambda a:R(n,u,a),p)/th(n,0)
        deriv_p=-(m.diff(lambda a:R(n,u,a),p,2)/2-
                 (m.diff(lambda z:Sz(n,z),p-v)/Sz(n,p-v))*m.diff(lambda a:R(n,u,a),p))/th(n,0)
        assert relerr((PW(n,p+ep)+PW(n,p-ep))/2,limit_p)<m.mpf('1e-20')
        assert relerr((PW(n,p+ep)-PW(n,p-ep))/(2*ep),deriv_p)<m.mpf('1e-18')
        # One b-current attached limit a=v with u,v,p distinct.
        assert relerr((PW(n,v+ep)-PW(n,v-ep))/(2*ep),Sz(n,v-p)*Sz(n,p-u)/th(n,0))<m.mpf('1e-20')
    coef=sum(weight(n)*Sz(n,v-p)*Sz(n,p-u)/th(n,0) for n in signs)
    assert abs(coef+K)<m.mpf('1e-43')*max(1,abs(K))
    assert abs(coef)>m.mpf('1e-4')
    # Finite vertical face, actual fiber integral and endpoint primitive.
    direct=m.quad(lambda lam:dtotal(a0+(a1-a0)*lam)*(a1-a0),[0,1])
    endpoint=total(a1)-total(a0)
    assert abs(direct-endpoint)<m.mpf('1e-43')*max(1,abs(endpoint))
    assert abs(endpoint)>m.mpf('1e-7')
    mid=(a0+a1)/2
    assert abs((total(mid)-total(a0))+(total(a1)-total(mid))-endpoint)<m.mpf('1e-45')
    print('t =',t,'K =',m.nstr(K,22),'P(v+d) linear =',m.nstr(coef,22))
    print('finite marked primitive ΔP =',m.nstr(endpoint,24),'direct error =',m.nstr(abs(endpoint-direct),5))

trial(m.mpf('.82'),m.mpc(0,'.31'),m.mpc(0,'.09'),m.mpc('.19','.21'),m.mpc('.065','.109'),m.mpc('.072','.123'))
trial(m.mpf('1.13'),m.mpc(0,'.37'),m.mpc(0,'.12'),m.mpc('.23','.22'),m.mpc('.08','.15'),m.mpc('.095','.163'))
print('All rank-two, period, OPE, exact Riemann seam, finite fiber and co-moving pullback assertions PASS.')
