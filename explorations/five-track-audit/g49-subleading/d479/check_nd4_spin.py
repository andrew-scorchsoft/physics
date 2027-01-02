#!/usr/bin/env python3
"""D479 direct lattice trace phase and theta identity fixtures."""
from itertools import product
import sympy as S
import mpmath as m
m.mp.dps=60
half=S.Rational(1,2)
# Actual ND4 odd integer occupation selects dotted opposite spin charges.
kept=[tuple(S.Rational(n,1)-half for n in ns) for ns in product([0,1],repeat=2) if sum(ns)%2]
assert set(kept)=={(half,-half),(-half,half)}
# Tangential PCO flips precisely one charge, giving same-sign undotted pair.
for p in kept:
    assert set([( -p[0],p[1]),(p[0],-p[1])])=={(half,half),(-half,-half)}
chars={3:(0,0),4:(0,1),2:(half,0),1:(half,1)}
rev={v:k for k,v in chars.items()}
for k,(a,b) in chars.items():
    ash=(a+half)%1
    tgt=rev[(ash,b)]
    assert tgt=={3:2,4:1,2:3,1:4}[k]
    phase=S.exp(-2*S.pi*S.I*ash*b).expand(complex=True)
    assert S.simplify(phase-( -1 if k==4 else 1))==0

# Theta characteristic normalization from parity on integer occupation, not a fitted sign.
for tau,z in [(m.mpc('.13','1.1'),m.mpc('.22','.07')),(m.mpc('0','0.51'),m.mpc('.4','.19')),(m.mpc('-.23','2.3'),m.mpc('-.2','.3'))]:
    for a,b in product([m.mpf('0'),m.mpf('.5')],[0,1]):
        def theta(sign):
            return sum(m.exp(m.pi*1j*tau*(k+a)**2+2*m.pi*1j*(k+a)*(sign*z/2+b/2)) for k in range(-22,23))
        def tr(sign):
            return sum((-1)**(b*k)*m.exp(m.pi*1j*tau*(k+a)**2+2*m.pi*1j*(k+a)*sign*z/2) for k in range(-22,23))
        for sg in [-1,1]:
            assert abs(tr(sg)-m.exp(-m.pi*1j*a*b)*theta(sg))<m.mpf('1e-55')
        assert abs(tr(1)**2-m.exp(-2*m.pi*1j*a*b)*theta(1)**2)<m.mpf('1e-55')
        parity=-1 if (a==m.mpf('.5') and b==1) else 1
        assert abs(theta(-1)-parity*theta(1))<m.mpf('1e-55')
    q=m.exp(m.pi*1j*tau); v=z/2
    T=lambda j,w:m.jtheta(j,m.pi*w,q)
    same=T(3,0)**2*T(3,v)**2-T(4,0)**2*T(4,v)**2-T(2,0)**2*T(2,v)**2
    opp=T(3,0)**2*T(2,v)**2+T(4,0)**2*T(1,v)**2-T(2,0)**2*T(3,v)**2
    wrong=opp-2*T(4,0)**2*T(1,v)**2
    assert abs(same)<m.mpf('1e-54') and abs(opp)<m.mpf('1e-54')
    assert abs(wrong)>m.mpf('1e-4')
    # Half-period transformation gives one i phase in theta4; squared relative minus.
    fac=q**(-m.mpf('.25'))*m.exp(-m.pi*1j*v)
    assert abs(T(3,v+tau/2)/fac-T(2,v))<m.mpf('1e-54')
    assert abs(T(2,v+tau/2)/fac-T(3,v))<m.mpf('1e-54')
    assert abs((T(4,v+tau/2)/fac)**2+T(1,v)**2)<m.mpf('1e-54')
# Fractional active-angle characteristic shift and two-plane phase, no index-swap approximation.
theta_char=lambda a,b,w,tau: sum(m.exp(m.pi*1j*tau*(k+a)**2+2*m.pi*1j*(k+a)*(w+b/2)) for k in range(-24,25))
for e in [m.mpf('.07'),m.mpf('-.11')]:
    nu=m.mpf('.5')+e
    tau=m.mpc('.12','.93'); z=m.mpc('.17','.24')
    for ss in [(nu-1,-nu),(nu,1-nu)]:
        for a,b in product([0,m.mpf('.5')],[0,1]):
            for si in ss:
                lhs=theta_char(a,b,si*(tau-z),tau)
                rhs=m.exp(-m.pi*1j*tau*si**2+2*m.pi*1j*si**2*z-m.pi*1j*b*si)*theta_char(a+si,b,-si*z,tau)
                assert abs(lhs-rhs)<m.mpf('1e-53')
            assert abs(m.exp(-m.pi*1j*b*sum(ss))-(-1)**b)<m.mpf('1e-55')
print('PASS: actual ND ground GSO parity, exterior charge-lattice trace phase, both spin sums, wrong odd sign and fractional phase')
