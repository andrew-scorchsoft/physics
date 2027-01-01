#!/usr/bin/env python3
"""Independent review of the curved-wall leading massive oscillator and the retained-heavy corner.

Uses mpmath's native Jacobi theta implementation (not the candidate engine),
symbolic half-period identity/series, direct angular quadrature and a
three-level Sylvester/Schur check. No physical coefficient claimed.
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 32

# First q=e^(-X/2) coefficient from the actual k=2 theta factors.
q, a, b, C, T, S = sp.symbols('q a b C T S')
# Divide out theta2's e^(-X/8) and eta^6's e^(-X/4).
t2zero, t2u = 2, 2*C
t3zero, t4zero, t3u = 1+2*q, 1-2*q, 1+2*q*(2*C*C-1)
raw = t2zero*t3zero**2/t4zero**2 * (T*t2u+S*t2zero*t3u/t3zero)
assert sp.diff(raw,q).subs(q,0).expand() == (4*(8*T*C+(4*C*C+4)*S)).expand()

# Mid-neck relative theta factors through q^3. For p,p+pi the
# theta1 and theta2 factors interchange. Averaging R and 1/R is exact.
R=(1+2*q*a)*(1-2*q*b)/((1+2*q*b)*(1-2*q*a))
avg=sp.cancel((R+1/R)/2)
series=sp.series(avg,q,0,4).removeO()
assert sp.expand(series-(1+8*q*q*(a-b)**2))==0

# Independent direct angular integration, not a t=1/sin u quadrature.
def theta(k,w,z):
    return mp.jtheta(k,w/2,z)
def theta_ratio(p,u,z):
    return theta(2,p-u,z)*theta(1,p+u,z)/(theta(2,p+u,z)*theta(1,p-u,z))
def average(p,u,z):
    R=theta_ratio(p,u,z)
    R2=theta_ratio(p+mp.pi,u,z)
    assert abs(R*R2-1)<mp.mpf('1e-27')
    return ((R+R2)/2).real
def stat(u,z,td,tn):
    den=2*mp.jtheta(1,u,z)/mp.jtheta(1,0,z,1)
    eta=z**(mp.mpf(1)/12)*mp.fprod(1-z**(2*j) for j in range(1,25))
    c2,c3,c4=[theta(i,0,z) for i in (2,3,4)]
    return 4*mp.pi*c2*c3**2/(eta**6*c4**2*den)*(td*theta(2,2*u,z)+tn*c2*theta(3,2*u,z)/c3)
def ground(u,td,tn):
    return 8*mp.pi*(td*mp.cos(u)+tn)/mp.sin(u)
def corr(alpha,ell,td=mp.mpf('.75'),tn=mp.mpf('.25'),f=mp.mpf('.5'),hjet=0):
    u0=mp.asin(1/mp.mpf(ell))
    def fn(u):
        s=mp.sin(u); z=1/(alpha*ell*s); X=-2*mp.log(z)
        p=mp.mpf('.63')+1j*f*X
        def diff(w):
            return stat(w,z,td,tn)*average(p,w,z)-ground(w,td,tn)
        return (diff(u)-diff(mp.pi-u))*mp.cot(u)*(-X)**hjet/(2*mp.pi)
    return mp.quad(fn,[u0,mp.sqrt(u0),mp.pi/4,mp.pi/2])
def predicted(alpha,ell,td=mp.mpf('.75')):
    return 32*td/(alpha*ell)*(ell*mp.sqrt(ell**2-1)-mp.acosh(ell))

# The exact averaging identity and improved endpoint estimate, with
# f away from a degenerating PCO section. No assumption about edge partner.
for X in [12,18,22]:
    z=mp.exp(-mp.mpf(X)/2)
    for f in [mp.mpf('.23'),mp.mpf('.5'),mp.mpf('.63')]:
        rad=mp.exp(-min(f,1-f)*X)
        p=mp.mpf('.63')+1j*f*X
        for u in [mp.mpf('1e-5'),mp.mpf('.2'),mp.mpf('.9'),mp.pi-mp.mpf('1e-5')]:
            A=average(p,u,z)
            assert abs(A-1)/(mp.sin(u)**2*rad**2)<200

for alpha,ell in [(120,12),(1200,12),(60,60),(180,180)]:
    ans=corr(alpha,ell); lead=predicted(alpha,ell)
    print('independent angular wall',alpha,ell,'exact correction',mp.nstr(ans,10),'first level',mp.nstr(lead,10))
    assert abs(ans/lead-1)<mp.mpf('.06')
    if alpha==ell and alpha>=180:
        assert abs(ans/mp.mpf(24)-1)<mp.mpf('.03')

# Exact first-level integral including its h derivative. As ell -> infinity,
# v=1/(ell sin u) gives weight sqrt(v²-ell^-2); as ell grows this tends to v.
# The ratio <log v> is exactly -1/2 under limiting v dv.
v=sp.symbols('v', positive=True)
assert sp.integrate(v,(v,0,1))==sp.Rational(1,2)
assert sp.integrate(v*sp.log(v),(v,0,1))==-sp.Rational(1,4)

# Mixed retained/heavy propagations and Schur contact are not pure-heavy.
h,N,X,L=sp.symbols('h N X L',positive=True)
s=sp.symbols('s',real=True)
d1=sp.simplify(sp.integrate(sp.exp(-N*s),(s,0,X)))
d2=sp.simplify(sp.integrate((X-s)*sp.exp(-N*s),(s,0,X)))
assert sp.simplify(d1-(1-sp.exp(-N*X))/N)==0
assert sp.simplify(d2-X/N+d1/N)==0
assert sp.limit(d1,X,sp.oo)==1/N
# Arbitrary generators, two distinct heavy levels (not the candidate's real two-level rotation).
J=sp.diag(h,h+sp.Rational(1,2),h+2)
A=sp.Matrix([[1,2,-1],[3,1,2],[-4,1,-1]])
B=sp.Matrix([[1,5,2],[1,1,-2],[1,-3,0]])
comm=lambda A,B:A*B-B*A
V,W=comm(A,J),comm(B,J)
U=(comm(A,W)+comm(B,V))/2
inv=sp.diag(2,sp.Rational(1,2))
left=U[0,0]
right=(V[:1,1:]*inv*W[1:,:1]+W[:1,1:]*inv*V[1:,:1])[0,0]
assert sp.simplify(left-right)==0
# Even after secular cancellation, the heat kernel's transported retained
# diagonal has a nonzero finite mixed endpoint residue in general.
P=sp.diag(1,0,0)
cross=(comm(A,comm(B,P))+comm(B,comm(A,P)))/2
assert cross[0,0] != 0
print('three-level mixed Schur contact cancels exactly; transported heat residue',cross[0,0])
print('independent soft review: pass')
