#!/usr/bin/env python3
"""Independent integrals for the balanced long-stub six-point disk in D390 BI-TEST.
Finite-cut Wick/overlap identity; exact symmetric triple-blob and shape transport;
independent finite-cut Ramond bulk plus diagonal PCO wall. No spectrum input.
"""
import mpmath as m
import sympy as S
m.mp.dps = 45

Q = lambda s: 2/m.expm1(s)
C = lambda s: 1+Q(s)
f = lambda s: Q(s)+Q(s)**2/2
lg = lambda s: m.log(-m.expm1(-s))

def check_pair(e,b,bump):
    c = lambda s: b+s*s/b*(1+bump*(1-s/b)**2) if s<b else b+s
    pts=[e,1,b,b+10,m.inf]
    integ = lambda g:m.quad(g,pts)
    zc = integ(lambda s:f(s)*c(s))-C(e)*b
    M = integ(lambda s:s*f(s))
    p1 = (integ(f)-C(e))*(integ(lambda s:f(s)*(c(s)-s))-C(e)*b)
    p2 = e*Q(e)**2+integ(lambda s:Q(s)**2)
    p3 = integ(lambda s:-2*f(s)*lg(s))-C(e)*M
    assert abs(p1+p2+p3+zc)<m.mpf('1e-32')
    assert abs(M-(e*Q(e)-2*lg(e)))<m.mpf('1e-35')
    assert abs(integ(lambda s:Q(s)**2)-(2*Q(e)+4*lg(e)))<m.mpf('1e-35')
    # Deliberately delete crossing-overlap rectangle: finite contamination after 4/e removal.
    return zc, e*Q(e)**2-4/e

for b,bump in [(m.mpf(14),m.mpf(0)),(m.mpf(16),m.mpf('1.4'))]:
    for e in [m.mpf('.04'),m.mpf('.002')]:
        zc,omit=check_pair(e,b,bump)
        print('pair cutoff',float(e),'b',float(b),'bump',float(bump),'zc(e)',float(zc),
              'omitted overlap term minus divergence',float(omit))

t=S.symbols('t',positive=True)
r=1/S.sqrt(1-t+t*t); x=r*(1-t); y=r*t
A=2*(1-t)/t+1-t/(1-t)-t
G=1+1/t**2+1/(1-t)**2
# P1 triangle wall, P2 is its reflected image.
wall=S.simplify(2/y*S.diff(x,t)+(1/y-1/x-1/r)*S.diff(y,t))
assert S.simplify(wall+3/(t*t-t+1)-1/(2*(t-1)))==0
wall0 = 2*S.integrate(wall,(t,0,S.Rational(1,2)))
assert S.simplify(wall0+2*S.pi/S.sqrt(3)+S.log(2))==0
# dL/ds for all three pair domains in the symmetric blob.
s=S.symbols('s',positive=True); L=S.sqrt(4-3*s*s)
inside0 = S.integrate(2*S.diff(L,s)/s,(s,0,2/S.sqrt(3)))
assert S.simplify(inside0+S.sqrt(3)*S.pi)==0
k0 = S.simplify(wall0-inside0)
assert S.simplify(k0-S.pi/S.sqrt(3)+S.log(2))==0

# For all smooth shape changes beta=log(R_new/R_old), left/right primitive
# shift dOmega_N plus area shift has the same density as the Ramond bulk.
assert S.simplify(-S.diff(A,t)-2*G+1+1/(1-t)**2)==0
assert A.subs(t,S.Rational(1,2))==S.Rational(3,2)
beta=t*t*(1-t)**2
shiftN = 2*S.integrate(A*S.diff(beta,t),(t,0,S.Rational(1,2))) - 4*S.integrate(G*beta,(t,0,S.Rational(1,2)))
shiftR = -2*S.integrate((1+1/(1-t)**2)*beta,(t,0,S.Rational(1,2)))+3*beta.subs(t,S.Rational(1,2))
assert shiftN==shiftR==S.Rational(17,240)
print('exact symmetric blob kappa=',k0,'shape transport delta=',shiftN)

def k_num(beta):
    R0=lambda t:1/m.sqrt(1-t+t*t)
    R=lambda t:R0(t)*m.exp(beta*t*t*(1-t)**2)
    # direct NS wall in half the symmetric contour with R(t) radius derivative.
    u = lambda t: (1-2*t)/(2*(1-t+t*t)) + beta*2*t*(1-t)*(1-2*t)
    # Avoid catastrophic endpoint cancellation in A*u+constant by explicit
    # sympy expression; derivative of beta is the shape contribution.
    w0 = lambda t: -3/(1-t+t*t)+1/(2*(t-1))
    Aw = lambda t: 2*(1-t)/t+1-t/(1-t)-t
    db = lambda t: beta*2*t*(1-t)*(1-2*t)
    wallN = 2*m.quad(lambda t:w0(t)+Aw(t)*db(t),[0,m.mpf('.5')])
    # NS area difference integrates the actual bounded sliver in polar coordinates;
    # the common pair overlap prescription fixes the same symmetric FP.
    e=m.mpf('1e-8'); smax=2/m.sqrt(3)
    I0=m.quad(lambda s:2*m.sqrt(max(0,4-3*s*s))/s**2,[e,m.mpf('.01'),1,smax])-4/e
    area=2*m.quad(lambda t: (1/(1-t)**2+1/t**2+1)*
                          (beta*t*t*(1-t)**2),[0,m.mpf('.5'),1])
    kN=wallN-I0-area
    # Ramond direct integral, not using the NS formula, with F1=F3 symmetry.
    # Integral r f(k*r) from lower bound to infinity is (a Q(a)-2ln(1-exp(-a)))/k^2.
    def IR(a,k): return (a*Q(a)-2*lg(a))/k**2
    LL=m.mpf(45)
    B=lambda rr:4*m.log(m.sinh(rr/4))-m.log(m.sinh(rr/2))
    results=[]
    for d in [m.mpf('1e-3'),m.mpf('1e-5')]:
        bulk=m.quad(lambda t:IR(d*R(t),1)+IR(d*(1-t)*R(t),1-t),[0,m.mpf('.5')])
        wallR=-B(2*LL)+B(d*R(m.mpf('.5')))
        results.append(bulk+wallR+LL)
    kR=results[-1]
    wanted=m.pi/m.sqrt(3)-m.log(2)+beta*m.mpf(17)/240
    assert abs(kN-wanted)<m.mpf('1e-7')
    assert abs(kR-wanted)<m.mpf('1e-8')
    assert abs(results[1]-wanted)<abs(results[0]-wanted)
    print('shape amplitude',float(beta),'kappa NS',float(kN),'kappa R',float(kR),
          'R finite-cut errors',*[float(x-wanted) for x in results])
    return wanted

for beta,b,bump in [(m.mpf(0),m.mpf(14),m.mpf(0)),(m.mpf(1),m.mpf(16),m.mpf('1.4'))]:
    k=k_num(beta)
    # exact limit of zc for arbitrary c with c'(0)=0
    cp=lambda s: 2*s/b*(1+bump*(1-s/b)**2)-2*bump*(s/b)**2*(1-s/b)
    zc=-b+m.quad(lambda s:Q(s)*cp(s),[0,1,b])-2*lg(b)
    if bump==0:
        closed=-b+4/b*(m.zeta(2)-m.polylog(2,m.exp(-b)))+2*lg(b)
        assert abs(zc-closed)<m.mpf('1e-38')
    z=zc+2*k
    print('balanced six-point coefficient z',float(z),'zc',float(zc), '2kappa',float(2*k))
# Restore the cyclic NS weights using the extended wall forms of
# TREE-TARGET at 89f14c8e. Geometry drops out even for an arbitrary radial jet.
u, rr = S.symbols('u rr', real=True, nonzero=True)
xx, yy = rr*(1-t), rr*t
dx, dy, dr = rr*((1-t)*u-1), rr*(t*u+1), rr*u
o12 = -2/rr*dy + 2/yy*dr
o13 = 2/yy*dx - 2/xx*dy
o23 = 2/rr*dx - 2/xx*dr
o34 = o23 + 2*(rr/xx-1+rr/yy)*dx/xx
o24 = o12 - 2*(rr/xx+xx/rr-1)*dr/rr
delta_wall = S.simplify((o13+o24+o12+o34)/4-(o12+o13)/2)
assert S.simplify(delta_wall+(t*t-t+1)/(2*(1-t)**2))==0
cyc_shift = 2*S.integrate(delta_wall,(t,0,S.Rational(1,2)))
assert S.simplify(cyc_shift-S.log(2)+S.Rational(3,2))==0
print('cyclic wall offset (NS) =',cyc_shift,'cyclic kappa =',S.simplify(k0+cyc_shift))
print('all sextic balanced long-stub checks passed')
