"""Projected resolvent and uniform heavy overlap: exact conditional tests."""
import sympy as s
import mpmath as mp
t,h,J=s.symbols('t h J')
A,B,C,D,E,F=s.symbols('A B C D E F')
m=h+J
# t is an auxiliary spectral parameter, not a new physical momentum on D(-1).
K=t+m+A*t*t+B*t*h+C*h*h+D*t*J+E*h*J+F*J*J
pole=s.Poly(s.expand(K.subs(t,-m)),h,J)
sol=s.solve(pole.coeffs(),(C,E,F))
assert sol=={C:-A+B,E:-2*A+B+D,F:-A+D}
assert s.expand(K.subs(sol)-(t+m)*(1+A*t+(B-A)*h+(D-A)*J))==0
res=s.expand(s.diff(K.subs(sol),t).subs(t,-m))
assert s.simplify(res-(1+(B-2*A)*h+(D-2*A)*J))==0
assert s.expand(K.subs(sol).subs({B:2*A,D:2*A})-(t+m)*(1+A*(t+m)))==0
print('Pole and residue leave arbitrary A(t+m)^2; static correction = A m².')
# Exact Schur projection identity in a finite 2x2 matrix.
a,r,e=s.symbols('a r e',positive=True)
# Propagator with normalized pole and one heavy overlap.
G=1/a+r/(a+e)
Kproj=s.cancel(1/G)
assert s.simplify(Kproj-a+a*a*r/(a+e+a*r))==0
print('Projected, residue-normalized inverse: a - a² r/(a+e+ar).')
# If r ~ h, h,J,t ~ h, first correction cubic rather than quadratic.
assert s.limit((Kproj-a).subs({a:h,r:h})/h**2,h,0,dir='+')==0
# EOM-square example with constant r gives a quadratic despite same pole and residue.
assert s.limit((Kproj-a).subs(a,h)/h**2,h,0,dir='+')==-r/e
# Coherent DD overlap analytic expansion: heavy B_h(a) = beta(a,1-2h)-1/a.
mp.mp.dps=40
def heavy(hh,aa):
    return mp.quad(lambda T: mp.exp(-aa*T)*mp.expm1(-2*hh*mp.log(-mp.expm1(-T))),[0,1,8,mp.inf])
for zz in [mp.mpf('-.7'),mp.mpf(0),mp.mpf('.7')]:
    for hh in [mp.mpf('.02'),mp.mpf('.01'),mp.mpf('.005')]:
        aa=hh*(1+zz)
        exact=mp.beta(aa,1-2*hh)-1/aa
        actual=heavy(hh,aa)
        assert abs(actual-exact)<mp.mpf('1e-30')
        assert abs(actual/hh-2*mp.zeta(2))<mp.mpf('.2')
        print('z,h,heavy/h, (K-a)/(h a²):',zz,hh,mp.nstr(actual/hh,10),mp.nstr(-actual/(hh*(1+aa*actual)),10))
# Bound via the analytic Banach-valued heavy resolvent: h0<1/2, Re(a)>=-r0>-1.
h0=mp.mpf('.24'); r0=mp.mpf('.65')
L=lambda T:-mp.log(-mp.expm1(-T))
M=mp.quad(lambda T:2*mp.exp(r0*T)*L(T)*mp.exp(2*h0*L(T)),[0,1,8,mp.inf])
for hh,aa in [(mp.mpf('.1'),mp.mpf('-.2')),(mp.mpf('.2'),mp.mpf('.2')),(mp.mpf('.04'),mp.mpf('-.5'))]:
    assert abs(heavy(hh,aa))<=hh*M
print('Uniform bound M(h0=.24,r0=.65)=',mp.nstr(M,12))
# Nonuniform truncation counterexample, each per-mode overlap vanishes at h=0 at fixed N.
# N degenerate heavy states with normalized residue r=h/N^0, total Nh.
for nn in (10,100,1000):
    hh=s.Rational(1,nn)
    # joint N=1/h path: total normalized overlap 1, versus limit at each fixed N.
    d=s.simplify(((Kproj-a)/a**2).subs({r:nn*hh,a:hh,e:1}))
    assert d==-1/(1+2*hh)
print('Nonuniform regulator example: individually small weights can sum to a nonzero static quadratic slope.')
