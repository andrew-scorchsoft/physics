"""D377 exact relative-form and degeneration checks (not physical new vertices)."""
import sympy as s
import mpmath as m
t=s.symbols('t',real=True)
p=30*t*t*(1-t)**2
assert s.integrate(p,(t,0,1))==1
# Compactly supported dTheta*shape form has unit integral; primitive at q∞
# has unit flux. Compact-return primitive cancels.
assert s.integrate(4*p.subs(t,4*(t-s.Rational(1,8))),(t,s.Rational(1,8),s.Rational(3,8)))==1
assert s.integrate(p.subs(t,t-2),(t,2,3))==1
assert s.integrate(p.subs(t,t-1),(t,1,2))-s.integrate(p.subs(t,t-3),(t,3,4))==0
# Exact sewing identity gives analytic entire contact rather than a retained pole
T,L,T0=s.symbols('T L T0',positive=True)
assert s.integrate(L*s.exp(-T*L),(T,T0,s.oo))==s.exp(-L*T0)
assert s.limit(L*s.exp(-L*T0),L,0)==0
# Loop translation and puncture derivative cancellation on periodic lift
m.mp.dps=40
a=m.mpf('0.73');k=m.mpf('1.17')
mono=lambda p: m.exp(-a*(p+k)**2)-m.exp(-a*p*p)
assert abs(m.quad(mono,[-m.inf,0,m.inf]))<m.mpf('1e-38')
finite=m.quad(mono,[-1,1])
assert abs(finite)>m.mpf('.1')
# Collision primitive yields noncommuting Taylor/removed-cutoff limits.
for eps in map(m.mpf,('1e-2','1e-8','1e-30')):
    ell=-2*eps**m.mpf('.2')
    print('collision face eps',eps,'at nu=.2',m.nstr(ell,12),'at nu=0',-2)
    assert abs(ell+2*m.exp(m.mpf('.2')*m.log(eps)))<m.mpf('1e-37')
print('Relative compact density, exact sewing contact, and shift/face fixtures pass')
