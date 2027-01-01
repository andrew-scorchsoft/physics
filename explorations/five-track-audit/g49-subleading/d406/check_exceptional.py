#!/usr/bin/env python
"""D406: local pure-IIB NS exceptional q1 endpoint; no full annulus claim."""
import mpmath as mp
import sympy as s

# Local sewing geometry directly from cubic vertex (2.82) and CO map (2.69).
q1, L, alpha, z, Q = s.symbols('q1 L alpha z Q', positive=True)
b=q1/(2*L); lam=L/alpha
zp=-2*b/(z-b)
assert s.simplify(lam*z*2*alpha*zp/(2-zp)+q1)==0
assert s.simplify(2*alpha*(zp-1)/(zp+1)-2*alpha*(z+b)/(3*b-z))==0
assert s.simplify(2*alpha/(1-2*zp)-2*alpha*(z-b)/(z+3*b))==0
# Exact fixed points and trace of side self-sewing, from w2/w3 above.
M2=s.Matrix([[2*alpha,2*alpha*b],[-1,3*b]])
M3=s.Matrix([[2*alpha,-2*alpha*b],[1,3*b]])
N=s.simplify(M2.inv()*s.Matrix([[0,-Q],[1,0]])*M3)
assert s.simplify(N[0,0]-N[1,1])==0
ratio2=s.simplify(N[0,1]/N[1,0]/b**2)
assert s.simplify(ratio2-(1-9*Q/(4*alpha**2))/(1-Q/(4*alpha**2)))==0
# Tr/2 sqrt(det) is negative in this lift. Its square is q1-independent.
tr2=s.simplify(s.trace(N)**2/(4*N.det()))
assert s.simplify(tr2-(1+3*Q/(4*alpha**2))**2*alpha**2/(4*Q))==0
print('Exact q1-independent sewing modulus and fixed-point ratio: PASS')

# NS exceptional finite complex. Basis ζ2,U,ζ1,κ2; graded commutators are sums.
QB=s.zeros(4); QB[2,1]=2
h=s.zeros(4); h[1,2]=s.Rational(1,2)
b0=s.zeros(4); b0[0,1]=1; b0[2,3]=1
P=s.diag(0,1,1,0)
assert QB*QB==s.zeros(4) and h*h==s.zeros(4)
assert QB*h+h*QB==P and QB*b0+b0*QB==s.zeros(4)
assert P*P==P and h*P==P*h==h
print('Exceptional contractible quartet pair only (not rigid BV pair): PASS')

# Derive long-cylinder small-v coefficient of C=P4(e-h4)-P3(e-h3).
r,p=s.symbols('r p', real=True)
# η^-12 = r^-1 (1+12r²+...), θ3,4=1±2r cos p+O(r⁴).
P3=s.series((1+2*r)**4*(1+12*r*r)/r,r,0,3).removeO()
P4=s.series((1-2*r)**4*(1+12*r*r)/r,r,0,3).removeO()
assert P3==128*r*r+36*r+8+1/r
assert P4==-128*r*r+36*r-8+1/r
h3=s.series(-2*r*s.sin(p)/(1+2*r*s.cos(p)),r,0,4).removeO()
h4=s.series(2*r*s.sin(p)/(1-2*r*s.cos(p)),r,0,4).removeO()
e0=s.cot(p/2)/2
e=e0+2*r*r*s.sin(p)
C=s.series(s.expand((P4-P3)*e+P3*h3-P4*h4),r,0,3).removeO().expand()
C0=-8*s.cot(p/2)-4*s.sin(p)
C1=-256*e0-16*s.sin(p)*s.cos(p)**2+64*s.sin(p)*s.cos(p)-176*s.sin(p)
assert s.simplify(C.coeff(r,0)-C0)==0
assert s.simplify(C.coeff(r,1))==0
assert s.simplify(C.coeff(r,2)-C1)==0
p0=s.pi/3
assert s.simplify(C0.subs(p,p0))==-10*s.sqrt(3)
assert s.simplify(s.diff(C0,p).subs(p,p0))==14
assert s.simplify(C1.subs(p,p0))==-202*s.sqrt(3)
x=s.symbols('x', positive=True)
# dp/dx, x=Q/alpha², follows directly from ratio2.
rr=s.sqrt((1-s.Rational(9,4)*x)/(1-s.Rational(1,4)*x))
pprime=s.diff(2*s.atan(rr/s.sqrt(3)),x).subs(x,0)
assert s.simplify(pprime)==-s.sqrt(3)/2
Cgeo=s.simplify(C1.subs(p,p0)+s.diff(C0,p).subs(p,p0)*pprime)
assert Cgeo==-209*s.sqrt(3)
# dT/dQ+1/(2Q) = -1/(4alpha²)+...; use trace to derive this.
# e^-T≈sqrt(x)(1+x/4), i.e. T+log(sqrt(x))≈-x/4.
eT=(1+s.Rational(3,4)*x-s.sqrt((1+s.Rational(3,4)*x)**2-4*x))/(2*s.sqrt(x))
assert s.simplify(s.series(eT/s.sqrt(x),x,0,2).removeO())==1+x/4
B1=s.simplify(-Cgeo/2-C0.subs(p,p0)/4)
assert B1==107*s.sqrt(3)
print('Endpoint projected remainder coefficient =',B1)

# Verify the spin-resolved elliptic identity from independently evaluated theta functions.
mp.mp.dps=55
def th(nu,p,r): return mp.jtheta(nu,p/2,r)
def E(p,r): return th(1,p,r)/(mp.jtheta(1,0,r,1)/2)
def logdiff(fn,p): return mp.diff(fn,p)/fn(p)
def source(nu,p,r):
    return logdiff(lambda v:E(v,r),p)-logdiff(lambda v:th(nu,v,r),p)
def eta12(r): return r*mp.nprod(lambda m:(1-r**(2*m))**12,[1,mp.inf])
def P(nu,r): return th(nu,0,r)**4/eta12(r)
maxerr=mp.mpf(0)
for r in map(mp.mpf,['.00001','.015','.18','.46']):
    for p in map(mp.mpf,['.37','1.03','2.24']):
        es=mp.diff(lambda v:mp.log(E(v,r)),p,3)
        for nu in (2,3,4):
            lhs=E(p,r)**2*(th(nu,0,r)/th(nu,p,r))**2*es
            rhs=2*source(nu,p,r)
            maxerr=max(maxerr,abs(lhs-rhs)/(1+abs(rhs)))
            assert abs(lhs-rhs)<mp.mpf('1e-47')*(1+abs(rhs))
        # Small-u expansion independently extracts q1 boundary vertical constant.
        u=mp.mpf('1e-10')
        for nu in (2,3,4):
            R=th(nu,2*u,r)/(th(nu,0,r)*E(2*u,r))*th(nu,p-u,r)*E(p+u,r)/(th(nu,p+u,r)*E(p-u,r))
            assert abs(R-1/(2*u)-source(nu,p,r))<mp.mpf('1e-8')
print('Per-spin identity and q1=0 independent primitive check: max rel err',mp.nstr(maxerr,5))

def T(Q,a):
    x=Q/(a*a); return mp.acosh((1+3*x/4)/(2*mp.sqrt(x)))
def Cp(Q,a):
    x=Q/(a*a); r=mp.exp(-T(Q,a))
    p=2*mp.atan(mp.sqrt((1-9*x/4)/(1-x/4))/mp.sqrt(3))
    return P(4,r)*source(4,p,r)-P(3,r)*source(3,p,r)
c0=-10*mp.sqrt(3)
def remainder(Q,a):
    return -(Cp(Q,a)-c0)/(2*Q)+Cp(Q,a)*(mp.diff(lambda v:T(v,a),Q)+1/(2*Q))
for a in map(mp.mpf,['40','160','640']):
    for qq in map(mp.mpf,['.001','.3','.99']):
        val=a*a*remainder(qq,a)
        # uniform small x errors; no L, q1 or tau-dependent fitting.
        print("error over x:",mp.nstr((val-107*mp.sqrt(3))*a*a/qq,12)); assert abs(val-107*mp.sqrt(3))<5000*qq/(a*a)
        print('alpha,Q,alpha² ΔB_Q:',int(a),mp.nstr(qq,3),mp.nstr(val,13))
# A direct integration test of the finite tail in Q, not an extracted coefficient alone.
for a in map(mp.mpf,['40','160']):
    val=mp.quad(lambda q: remainder(q,a),[mp.mpf('1e-9'),mp.mpf('.2'),mp.mpf('.7'),1])
    # O(1e-9) missing interval after rescaling; remainder smooth at 0.
    assert abs(a*a*val-107*mp.sqrt(3))<5000/(a*a)
    print('alpha, integrated projected endpoint remainder:',int(a),mp.nstr(val,14))
print('All exceptional local endpoint checks passed; global gauge measure not tested.')
