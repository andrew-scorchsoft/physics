"""D386 even-spin separating spectator, ghost/QA endpoint, kinetic seam."""
import mpmath as m
import sympy as s
from itertools import permutations
m.mp.dps=50
def close(a,b,eps='1e-25'): assert abs(a-b)<m.mpf(eps)*max(1,abs(a),abs(b)), (a,b)
def run(t):
    tau=1j*t; q=m.exp(-m.pi*t)
    def th(n,z):return m.jtheta(n,m.pi*z,q)
    E=lambda z:th(1,z)/m.diff(lambda zz:th(1,zz),0)
    F=lambda z:m.diff(E,z)/E(z)
    S=lambda n,z:th(n,z)/(th(n,0)*E(z))
    Sp=lambda n,z:m.diff(lambda w:S(n,w),z)
    logSp=lambda n,z:Sp(n,z)/S(n,z)
    F2=lambda z:m.diff(F,z,2)
    d=m.mpc('.13','.071'); x=m.mpc('.19','.14'); a=d;p=x;u=0
    for n in (2,3,4):
        T=1/(th(n,0)*S(n,d)**2)
        close(T*F2(d),-2*logSp(n,d)/th(n,0))
        G=lambda r,w:-S(n,r-w)
        K=lambda r,w:G(r,w)+S(n,r)*S(n,a-w)/S(n,d)
        B=1/(th(n,0)*S(n,d))
        R=lambda A,w:S(n,A-w)/S(n,A)
        N=lambda w:S(n,w)*R(a,w)
        # Derivative of QA-marked primitive from both conditional contractions.
        Phi=lambda A:R(A,p)*(S(n,p)*logSp(n,A)-Sp(n,p))/th(n,0)
        mark_fiber=B*(m.diff(lambda wr:m.diff(lambda zz:K(wr,zz),u),a)*N(p)+m.diff(lambda wr:K(wr,p),a)*m.diff(lambda zz:K(p,zz),u))
        close(mark_fiber,m.diff(Phi,a))
        # Distinct current pair, conditional rank-one Wick permanent with pole
        # limits for δ' constraints, normalized by plain YP pair.
        r=m.mpc('.26','.03')
        e=m.mpf('1e-12'); w=u+e; zz=a+2*e
        rows=[w,p,r]; cols=[zz,p,r]
        mat=[[N(rr) if i==j and i>0 else K(rr,cc) for j,cc in enumerate(cols)] for i,rr in enumerate(rows)]
        per=sum(m.fprod(mat[i][j] for i,j in enumerate(perm)) for perm in permutations(range(3)))
        L=lambda rr,cc:S(n,rr)*R(a,cc)
        pred=6*N(r)*N(p)+G(r,p)*G(p,r)+2*(G(r,p)*L(p,r)+L(r,p)*G(p,r))
        close(per/K(w,zz),pred,'1e-9')
        # Current coincidence regular part equals derivative + T extra term.
        Jreg=T*(4*(-logSp(n,d))*N(p)+2*m.diff(lambda A:S(n,p)*R(A,p),a)+S(n,a-p)**2)
        Jreg2=m.diff(lambda A:2*S(n,p)*R(A,p)/(th(n,0)*S(n,A)**2),a)+T*S(n,a-p)**2
        close(Jreg,Jreg2)
        eps=m.mpf('1e-12')
        def Hw(A):
            Rp=R(A,p); Np=S(n,p)*Rp
            return -(Np*logSp(n,A)+Rp**2*m.diff(F,A)/2)/th(n,0)
        close(Hw(eps),-S(n,p)**2/(2*th(n,0)),'1e-9')
        close(-Phi(eps)/2,-S(n,p)**2/(2*th(n,0)),'1e-9')
        # Single QA primitive matches unmarked A horizontal for arbitrary d.
        close(T*F2(d)/4,-logSp(n,d)/(2*th(n,0)))
    delta={2:-1,3:1,4:-1}
    pure={n:delta[n]*th(n,0)**4 for n in delta}
    mixed={n:delta[n]*th(n,0)**2*th(n,tau/2)**2 for n in delta}
    close(sum(pure.values()),0)
    close(sum(mixed.values()),0)
    close(mixed[4],0)
    close(mixed[3],-mixed[2])
    C=mixed[3]
    for ptest in [m.mpc('.19','.11'),m.mpc('.27','.05')]:
        close(sum(pure[n]*S(n,ptest)**2 for n in delta),0)
        z=sum(mixed[n]*S(n,ptest)**2 for n in delta)
        close(z,C*m.pi**2*th(4,0)**4)
        eta3=m.diff(lambda z:th(1,z),0)/(2*m.pi)
        close(z/(2*eta3**2*th(1,tau/2)**2),-2*m.pi**2)

        assert abs(z)>m.mpf('1e-5')
    Hp=sum(pure[n]*logSp(n,d) for n in delta)
    Hm=sum(mixed[n]*logSp(n,d) for n in delta)
    assert abs(Hp)>m.mpf('1e-7') and abs(Hm)>m.mpf('1e-7')
    eps=m.mpf('1e-6')
    assert abs(sum(pure[n]*logSp(n,eps) for n in delta))<m.mpf('1e-12')
    close(sum(mixed[n]*logSp(n,eps) for n in delta)/eps,C*m.pi**2*th(4,0)**4,'1e-9')
    print("t",t,"uniform ND4 attached W spin",m.nstr(C*m.pi**2*th(4,0)**4,18))
for t in [m.mpf('.72'),m.mpf('1.15')]:run(t)
# Direct local OPE sign/finite coefficient, SWY X2 ghost terms:
d,j,c,dc=s.symbols('d j c dc')
bC=dc/d-c/d**2
eta_prime=-2*d*(1+2*d*j)
eta=d**2*(1+2*d*j)
ghost=s.expand((eta_prime*bC+s.diff(eta*bC,d))/4)
assert s.expand(ghost).coeff(d,-1)==c/2
assert s.expand(ghost).coeff(d,0)==-dc/4+c*j/2
# Physical proper-time short/long mixed NS ground propagator.
Y,D,M,L=s.symbols('Y D M L',positive=True)
alpha=s.sqrt(Y)/M**2
h=D**2/(4*s.pi**2*alpha)
ms=h/alpha
Dy=lambda f:Y*s.diff(f,Y)
short=(1-s.exp(-L*ms))/ms
long=s.exp(-L*ms)/ms
assert s.simplify(Dy(ms)+ms)==0
assert s.simplify(Dy(short)+Dy(long)-1/ms)==0
assert s.simplify(Dy(short)-(1-(1+L*ms)*s.exp(-L*ms))/ms)==0
assert s.limit(Dy(short)/(ms*L**2),D,0)==s.Rational(1,2)
print("D386 auxiliary/vertical, marked spectator, pure/ND4 spin, local OPE and common-cut tests pass.")

# Absolute *relative* real NS one-sided pure-disk auxiliary and vertical
# mixed-cell endpoint normalization in common SWY orientation.
Tr,alpha,g,R,C=s.symbols("Tr alpha g R C",positive=True)
k=s.symbols("k",nonzero=True)
# pure auxiliary Wick factors at z=i,v=-i,u=0
bc=1; etaxi=-1; ph=2*s.I; psi=-Tr/(2*s.I)
JA=s.simplify(-s.Rational(1,4)*bc*etaxi*ph*psi)
assert JA==-Tr/4
# pure translation from closed matter PCO and current term
Jx=s.simplify((-1/s.sqrt(2*alpha))*(alpha/2)*(2*s.I)*s.I*(k*Tr/2))
ANS=s.simplify(Jx/(s.I*s.pi*s.sqrt(alpha/2)*k))
assert s.simplify(JA/ANS+s.I*s.pi/2)==0
ratiohol=s.simplify((-R/4)*(-2/C)*JA/ANS).subs(C,s.pi**3/g)
delta_aux=2*ratiohol # opposite PCO placement has the opposite sign
# vertical difference is −(5−3 cosθ)/4 at DD = −2
pref=(-2*s.I)*(1/(2*alpha))*(alpha/8)
delta_vert=s.simplify((-2/pref)*(g*R/(32*s.pi**2)))
assert s.simplify(delta_aux-delta_vert)==0
assert s.simplify(delta_aux+s.I*g*R/(2*s.pi**2))==0
# δτ is complex (RR+i NS)/sqrt2, half of relative NS source.
assert s.simplify(ratiohol/2+s.I*g*R/(8*s.pi**2))==0
print("Agmon/SWY one-sided real NS and complex scalar disk auxiliary/vertical coefficients agree.")
