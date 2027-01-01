"""Actual D348 lower finite derivative and same-ray ordinary gauge transport.
Not a proof of the exceptional RR potential or entire physical UV source."""
import mpmath as m
import sympy as s
m.mp.dps=40
def E(Q,t):return m.sin(t/2)**(-Q)
def T0(Q):return 2*m.log(2)-m.euler-m.digamma(1-Q/2)
def I(Q,zeta):return m.quad(lambda t:E(Q,t)*m.exp(1j*zeta*t/m.pi),[0,m.pi/2,m.pi])
def T(Q,zeta):
    # Exact pole-subtracted remainder, exponential difference evaluated
    # without endpoint cancellation.
    return m.exp(1j*zeta)*T0(Q)+m.quad(lambda t:E(Q,t)*m.exp(1j*zeta)*m.expm1(1j*zeta*(t/m.pi-1))*m.tan(t/2),[0,m.pi/2,m.pi])
for Q in (m.mpf('-.1'),m.mpf('0'),m.mpf('.2')):
    for delta in (m.mpf('1e-3'),m.mpf('1e-5')):
        integral=m.quad(lambda t:E(Q,t)*m.tan(t/2),[0,m.pi/2,m.pi-delta])
        assert abs(integral-2*m.log(1/delta)-T0(Q))<delta**2
    M=m.quad(lambda t:t*E(Q,t),[0,m.pi/2,m.pi])
    F=lambda zeta:(m.pi*Q*I(Q,zeta)-1j*zeta*T(Q,zeta))/8 # C_D F, Z=1
    assert abs(m.diff(F,0)-1j*(Q*M-T0(Q))/8)<m.mpf('1e-32')
    # chart change delta=c q has T shift -2 log c
    c=m.mpf('1.7');q=m.mpf('1e-6')
    val=m.quad(lambda t:E(Q,t)*m.tan(t/2),[0,m.pi/2,m.pi-c*q])
    assert abs(val-2*m.log(1/q)-(T0(Q)-2*m.log(c)))<10*q**2
# Explicit same ray symbols in orthonormal tangent/normal 2-plane.
A,B=s.symbols('A B',positive=True)
p=s.Matrix([A,s.I*A]);k=s.Matrix([B,-s.I*B]);ell=k/(p.T*k)[0]
assert (p.T*p)[0]==(k.T*k)[0]==0
assert s.simplify((p.T*ell)[0]-1)==0
assert s.simplify((k.T*ell)[0])==0
assert s.simplify(k[1]*ell[1]+B/(2*A))==0
assert s.simplify(k[0]*ell[0]-B/(2*A))==0
# Normal-only lower derivative yields B/A times chart constant; full
# relative displacement quotient is entire at A=0.
r=s.symbols('r',real=True)
diff=ell[1]*(s.exp(-A*r)-1)
assert s.simplify(s.limit(diff,A,0)-s.I*r/2)==0
# finite-r numerical uniform parity of relative-coordinate derivative.
# Use real r along DD axis, zeta=-i B_s r, Q=-B_s²; factor C_D absorbed.
Lam=m.mpf(2)
def F(r,Bs):
    h=r*r/(4*m.pi*m.pi);Q=-Bs*Bs;zeta=-1j*Bs*r
    return m.exp(-Lam*h)*(m.pi*Q*I(Q,zeta)-1j*zeta*T(Q,zeta))/8
def shift(r,As):return -1j*m.expm1(-As*r)/(2*As)
for r0 in (m.mpf('.01'),m.mpf('.2'),m.mpf('1')):
    for bs in (m.mpf('.1'),m.mpf('.01')):
        d0=m.diff(lambda r:F(r,bs),r0)
        dm=m.diff(lambda r:F(r,bs),-r0)
        for a0 in (m.mpf('.2'),m.mpf('1e-3'),m.mpf('1e-8')):
            dp=shift(r0,a0);dn=shift(-r0,a0)
            assert abs(dp)<=r0*m.exp(a0*r0)/2
            even=(dp*d0+dn*dm)/2
            assert abs(even)<bs*r0*r0 # loose uniform fixture, not proof
print('D388 actual lower angular constant, common chart, same-ray phase and uniform fixture PASS')
# Fixed-M ordinary offshell neutral quotient: Euclidean angular trace,
# heat measure and short/long identity (no potential map).
q2,qN2,alpha,L=s.symbols('q2 qN2 alpha L',positive=True)
f=qN2/q2; ss=alpha*q2/2
short=f*(1-s.exp(-L*ss));long=f*s.exp(-L*ss)
assert s.simplify(short+long-f)==0
assert s.simplify(s.diff(short,alpha)+s.diff(long,alpha))==0
assert s.simplify(s.diff(short,L)+s.diff(long,L))==0
u=s.symbols('u',positive=True)
assert s.limit((f*(1-s.exp(-L*ss))).subs(qN2,u*q2),q2,0)==0
# On S^9 the ND fraction is Beta(2,3) for real Euclidean 4+6.
assert s.simplify((s.beta(3,3)/s.beta(2,3)).rewrite(s.gamma))==s.Rational(2,5)
c=s.symbols('c',positive=True)
# Radial heat integral and sphere area S^9=2*pi^5/Gamma(5).
assert s.simplify(s.Rational(2,5)*2*s.pi**5/s.gamma(5)*s.integrate(u**9*s.exp(-c*u*u),(u,0,s.oo))-s.Rational(2,5)*s.pi**5/c**5)==0
print('D388 ordinary offshell ratio/Euclidean trace and heat kernel PASS')
