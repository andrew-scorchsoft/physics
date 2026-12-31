#!/usr/bin/env python3
"""D345 actual leading D3 conversion tests, specified Maxwell/translation sector.

These are fixed-cut analytic endpoint computations and not a full OSFT pushforward.
"""
import sympy as s
import mpmath as m
m.mp.dps=40
r,a,d,qK,K2,p2,L,g,ap=s.symbols('r a d qK K2 p2 L g ap', positive=True)
# In the scalar-open vertex V_a=q_a p_parallel^2 F(p^2), the physical closed q
# is null and p=-q_parallel. The off-shell contact cancels the denominator exactly.
F=s.Function('F')
q=s.Symbol('q')
numerator=q*p2*F(p2)
assert s.simplify(numerator*s.exp(-L*p2)/p2-q*F(p2)*s.exp(-L*p2))==0
# Current 2 d r chi, Fourier transform in six transverse dimensions.
# Integral chi_a e^(-r chi²+i K·chi) / integral e^(-r chi²) = i K_a/(2r) e^(-K²/(4r)).
# q_a contraction times current gives i d (q·K) exp[-K²/(4r)].
x,k=s.symbols('x k', real=True)
I=s.sqrt(s.pi/r)*s.exp(-k*k/(4*r))
assert s.simplify(-s.I*s.diff(I,k)/I-s.I*k/(2*r))==0
# Current exchange coefficient from D315: F_L = c² r²/[2(4pi L)^2].
c2=2*s.pi*g*ap**2
a_expr=g/(16*s.pi**3)
n=s.Symbol('n', integer=True, nonnegative=True)
radial_m2=s.gamma(n+s.Rational(5,2))/s.gamma(n+s.Rational(3,2))/a_expr
radial_m2=s.simplify(s.expand_func(radial_m2))
assert s.simplify(radial_m2-(n+s.Rational(3,2))/a_expr)==0
# δtau2/τ2 / K=-g/(4pi), with δbar_tau=0 and K=2pi i δtau.
delta=s.Symbol('delta')
tau2_over_K=s.simplify((g*delta/(2*s.I))/(2*s.pi*s.I*delta))
assert tau2_over_K==-g/(4*s.pi)
# Single kinetic insertion in transverse propagator, opposite sign of δK:
F_L_avg=c2*radial_m2/(2*(4*s.pi*L)**2)
result=s.simplify(-tau2_over_K*F_L_avg)
assert s.simplify(result-g*s.pi*ap**2*(n+s.Rational(3,2))/(4*L**2))==0
assert s.simplify(result.subs(n,2)-2*result.subs(n,1)+result.subs(n,0))==0
print('Exact physical soft scalar one-open inverse-propagator contact: O(q_a).')
print('D3 scalar-source Gaussian transform: i d q·K exp(-K²/(4r)).')
print('Ordinary-order Maxwell kinetic contact (selected sector):',result)
# Four complement windows for product of two Schwinger propagators; kinetic p²
# cancels one denominator, and current p² cancels the remaining one. Heat moments
# therefore depend only on the sum of the two stubs.
T,S,T0,S0=s.symbols('T S T0 S0', positive=True)
def G(t,u): return 1/(4*s.pi*(t+u))**2
ss=G(T0,S0)-G(T,S0)-G(T0,S)+G(T,S)
sl=G(T0,S)-G(T,S)
ls=G(T,S0)-G(T,S)
ll=G(T,S)
assert s.simplify(ss+sl+ls+ll-G(T0,S0))==0
print('Unequal split contact: all four windows sum to fixed lower-cut heat integral.')
# Direct quadratures: 4D measure (2π)^-4 * 2π² p³dp.
for t,u in [(m.mpf(2),m.mpf(5)),(m.mpf('.1'),m.mpf('1.7'))]:
    integral=m.quad(lambda p:p**3*m.exp(-(t+u)*p*p),[0,m.inf])/(8*m.pi**2)
    expected=1/(4*m.pi*(t+u))**2
    assert abs(integral-expected)<m.mpf('1e-31')
# Scalar source phase: choose fixed hard K and q. Exact Gaussian test at finite r.
for rr,kk,qq in [(m.mpf('0.7'),m.mpf('.4'),m.mpf('.02')),(m.mpf('2.3'),m.mpf('.1'),m.mpf('.005'))]:
    ratio=m.quad(lambda x:x*m.exp(-rr*x*x+1j*kk*x),[-m.inf,m.inf])/m.sqrt(m.pi/rr)
    target=1j*kk/(2*rr)*m.exp(-kk*kk/(4*rr))
    assert abs(ratio-target)<m.mpf('1e-31')
    assert abs(2*rr*qq*ratio-1j*qq*kk*m.exp(-kk*kk/(4*rr)))<m.mpf('1e-31')
print('Independent radial/Cartesian Gaussian quadratures passed.')
# Actual quadratic neutral D3 derivative vertex has tangential (P²)^2.
# Closed kernel at zero transverse position; Euclidean p2≥0, fixed T.
for tt in [m.mpf('0.6'),m.mpf('3')]:
    bound=1/(2*(4*m.pi)**3*tt**2)
    zero=m.quad(lambda l:l**(-3),[tt,m.inf])/(4*m.pi)**3
    assert abs(zero-bound)<m.mpf('1e-32')
    for pp in [m.mpf('0.03'),m.mpf('0.001')]:
        exact=pp**2*m.quad(lambda l:l**(-3)*m.exp(-l*pp),[tt,m.inf])/(4*m.pi)**3
        assert abs(exact)<=pp**2*bound
print('Closed two-scalar quadratic derivative endpoint: fixed-cut bound O((P²)^2) verified.')
