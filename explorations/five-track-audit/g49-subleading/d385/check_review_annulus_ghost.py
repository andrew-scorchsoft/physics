"""Independent theta derivative/period tests for D385's specified matter component.
Not a complete projected physical annulus."""
import mpmath as m
m.mp.dps=55
SIG={2:-1,3:1,4:-1}
for tau,x in ((.8j,.085j),(1.3j,.17j),(.51j,.095j)):
    tau=m.mpc(tau);x=m.mpc(x)
    q=m.exp(m.pi*1j*tau)
    th=lambda n,z:m.jtheta(n,m.pi*z,q)
    tp=lambda n,z:m.diff(lambda w:th(n,w),z)
    K=th(1,x)**2*tp(1,0)**2
    F=lambda z:tp(1,z)/th(1,z)
    def SN(n,s,t):
        return SIG[n]*th(n,0)**3*th(n,x)*th(n,x+s-t)/th(n,s+t)
    def S(s,t):
        return m.fsum(SN(n,s,t) for n in SIG)
    def T(s,t):
        return m.fsum(SN(n,s,t)*tp(n,s+t)/th(n,s+t) for n in SIG)
    def R(a,b):
        return m.fsum(SIG[n]*th(n,0)**2*th(n,a)*th(n,b) for n in SIG)
    assert abs(R(x+.04,x-.07)-2*th(1,x-.015)**2*th(1,.055)**2)<m.mpf('1e-14')
    assert abs(m.diff(lambda a:R(a,x),x,2)-K)<m.mpf('1e-47')
    # Denominator heat derivative, independent of derivative of S.
    D=m.fsum(SIG[n]*th(n,0)*m.diff(lambda z:th(n,z),0,2)*th(n,x)**2 for n in SIG)
    assert abs(D+K)<m.mpf('1e-47')
    assert abs(m.diff(lambda s:S(s,0),0,2)-2*K)<m.mpf('1e-47')
    assert abs(m.diff(lambda t:S(0,t),0,2)-2*K)<m.mpf('1e-47')
    assert abs(m.diff(lambda s:m.diff(lambda t:S(s,t),0),0))<m.mpf('1e-47')
    assert abs(m.diff(lambda s:T(s,0),0)+K)<m.mpf('1e-47')
    assert abs(m.diff(lambda t:T(0,t),0)+K)<m.mpf('1e-47')
    assert abs(T(.03,-.03))<m.mpf('1e-47')
    d=m.mpc(0,'.005')
    P=lambda p:(F(p)-F(p-d))*S(0,d)-T(0,d)
    # Closed period of the reduced scalar one-form in doubled torus.
    # A path avoids both source charges and no winding occurs as d→0.
    p0=m.mpc('.12','.23')
    Aperiod=m.quad(lambda a:P(p0+a),[0,.25,.5,.75,1])
    Bperiod=m.quad(lambda b:tau*P(p0+tau*b),[0,.25,.5,.75,1])
    assert abs(Aperiod+T(0,d))<m.mpf('1e-45')
    assert abs(Bperiod+tau*T(0,d)+2*m.pi*1j*d*S(0,d))<m.mpf('1e-45')
    assert abs(Aperiod)>m.mpf('1e-6')
    # Actual physical strip involution for a vertical BCC boundary:
    # p*=-conj(p), normal path has dp*=-dp.
    I=m.quad(lambda r:P(m.mpc(r,'.23'))+P(m.mpc(-r,'.23')),[.12,.19])
    dsmall=m.mpc(0,'1e-6')
    Psmall=lambda p:(F(p)-F(p-dsmall))*S(0,dsmall)-T(0,dsmall)
    Ismall=m.quad(lambda r:Psmall(m.mpc(r,'.23'))+Psmall(m.mpc(-r,'.23')),[.12,.19])
    assert abs(Ismall/(dsmall*K*m.mpf('.14'))-1)<m.mpf('1e-4')
    assert abs(I)>m.mpf('1e-6')
    # Spurious denominator simple zero and harmonic double pole at each
    # even characteristic half-period, generically nonzero residue.
    for n,z0 in ((2,m.mpf('.5')),(3,(1+tau)/2),(4,tau/2)):
        assert abs(th(n,z0))<m.mpf('1e-48')
        residue=SIG[n]*th(n,0)**3*th(n,x)*th(n,x-z0)/tp(n,z0)
        assert abs(residue)>m.mpf('1e-6')
        eta=m.mpf('1e-16')
        assert abs(eta*S(0,z0+eta)-residue)<m.mpf('1e-11')
        assert abs(eta**2*T(0,z0+eta)-residue)<m.mpf('1e-11')
    print('tau,x',tau,x,'A-period',m.nstr(Aperiod,10),'normal reflected line',m.nstr(I,10))
print('Independent theta, derivative, spurious-pole and compact paths PASS')

# Independently check OSFT ghost-only branch. Charge neutral constrained
# beta-gamma Gaussian; no assumption about equality to matter branch.
tau=m.mpc(0,'.8'); x=m.mpc(0,'.085'); v=0;u=2*x
q=m.exp(m.pi*1j*tau)
th=lambda n,z:m.jtheta(n,m.pi*z,q)
tp=lambda n,z:m.diff(lambda w:th(n,w),z)
E=lambda z:th(1,z)/tp(1,0)
K=th(1,x)**2*tp(1,0)**2
Sz=lambda n,z:th(n,z)/(th(n,0)*E(z))
def Rz(n,a,z):
    return Sz(n,a-z)/Sz(n,a-v)
def PG(n,a,p):
    return -Rz(n,a,p)*(Sz(n,p-v)*Rz(n,a,u)-Sz(n,p-u))/th(n,0)
for p in (m.mpc('.15','.03'),m.mpc('.23','.25')):
    D=m.fsum(SIG[n]*th(n,0)**2*th(n,x)**2*Sz(n,v-p)*Sz(n,p-u) for n in SIG)
    assert abs(D+K)<m.mpf('1e-46')
    a=m.mpc('.04','.02')
    for n in SIG:
        # Delta-constrained covariance and one-current normal ordering.
        Kc=lambda z,w:-Sz(n,z-w)+Sz(n,z-v)*Rz(n,a,w)
        selfterm=Sz(n,p-v)*Rz(n,a,p)
        B=1/(th(n,0)*Sz(n,a-v))
        assert abs(B-E(a-v)/th(n,a-v))<m.mpf('1e-49')
        assert abs(Kc(a,u))+abs(Kc(a,p))<m.mpf('1e-46')
        Dwick=B*(m.diff(lambda z:Kc(z,u),a)*selfterm+
                 m.diff(lambda z:Kc(z,p),a)*Kc(p,u))
        assert abs(Dwick-m.diff(lambda z:PG(n,z,p),a))<m.mpf('1e-45')
    def G(a):
        return m.fsum(SIG[n]*th(n,0)**3*th(n,x)**2*PG(n,a,p) for n in SIG)
    d=m.mpc(0,'1e-6')
    assert abs(G(v+d)/d+K)<m.mpf('1e-4')
    # Vertical difference equals integrating its derivative along the
    # nonsingular compact path a0 to a1.
    a0=m.mpc('.03','.02');a1=m.mpc('.05','.03')
    integ=(a1-a0)*m.quad(lambda t:m.diff(G,a0+(a1-a0)*t),[0,1])
    assert abs(integ-(G(a1)-G(a0)))<m.mpf('1e-45')
print('OSFT ghost-only constrained Gaussian primitive and slope −K independently PASS.')
