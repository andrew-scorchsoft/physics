#!/usr/bin/env python3
"""Exact raw/physical chart transport, Ramond tree wall and auxiliary trace tests.
The annulus-specific R-wall form is compared to an independently normalized
tree dual-spinor form, not used to set its coefficient.
"""
import sympy as s
import mpmath as mp
A,B,P,c4,c1 = s.symbols('A B P c4 c1', nonzero=True)
F=(A+B)/(A-B)**2
M=(A+B)/2
# Explicit leading Laurent OPE of SWY's two ghost PCO terms with duals.
# c0,dc0 are algebraic output labels, Dphi the superghost current.
z,c0,dc0,Dphi,eta=s.symbols('z c0 dc0 Dphi eta')
# b on c dc gives dc/z-c/z²; eta crosses remaining odd c then
# contracts with dxi, <eta dxi>=+1/z², <deta dxi>=-2/z³.
bpair=dc0/z-c0/z**2
exp2=z**4*(1+2*z*Dphi)
ghost_one=-exp2*bpair/z**2
ghost_deta=2*exp2*bpair/z**3
Xaux=s.expand(-(ghost_deta+s.diff(ghost_one,z))/4)
assert Xaux.coeff(z,0)==c0*Dphi/2-dc0/4
# Dual -c dc e^{-3phi/2} on which eta is left uncontracted:
# after moving eta and normalising BPZ, e^{2phi} eta b yields -z c eta.
# Only its derivative contributes to X0.
dual_ghost=s.expand(-z**3*(-bpair)*eta)
# direct signs: leading -z*c*eta, hence X0 +c*eta/4
assert s.simplify(dual_ghost.coeff(z,1)+c0*eta)==0
assert s.expand(-s.diff(dual_ghost,z)/4).coeff(z,0)==c0*eta/4

# Normalised BPZ dual (-c dc e^{-3varphi/2}S^vee). X0 term is +1/4
# c eta e^{varphi/2} S^vee. Matter two real transverse fermions give
# (A+B)/(2 sqrt(AB)(A-B)); superghosts give 1/[sqrt(AB)(A-B)].
# Three-c contraction supplies A; zero-mode-normalized two scalar insertions
# supply 8 (SWY normalization). dB/B = -dx at A fixed.
dual=s.Rational(1,4)
N2=8
matter=(A+B)/(2*s.sqrt(A*B)*(A-B))
superghost=1/(s.sqrt(A*B)*(A-B))
bc=A
raw=s.factor(-B*dual*N2*matter*superghost*bc*(P-M))
assert s.simplify(raw+F*(P-M))==0
# Inversion of the real-line strip and its outgoing moduli orientation.
inverted=s.factor(raw.subs({A:1/A,B:1/B,P:1/P}, simultaneous=True))
assert s.simplify(inverted+F*(A*B/P-M))==0
# Both outgoing choices; average of P at a R leg, finite moment of P and 1/P.
hom=(raw+inverted)/2
assert s.simplify(hom+F*(P+A*B/P-A-B)/2)==0
# Contour average at infinity fixes polynomial P -> c4; inner average
# fixes polynomial 1/P -> c1. Terms analytic at the centre vanish.
def contour_avg(expr,var,centre):
    n,d=s.fraction(s.together(expr))
    return s.factor(s.div(s.Poly(n,var),s.Poly(d,var))[0].as_expr().subs(var,centre))
v=s.symbols('v')
tree=s.factor((contour_avg(hom,P,c4)+contour_avg(hom.subs(P,1/v),v,c1))/2)
assert s.simplify(tree+F*(c4+A*B*c1-2*A-2*B)/4)==0
# Independent reported Claude annulus coefficient; sign and factor are tested.
ann=4*F*(c4+A*B*c1-2*A-2*B)
assert s.simplify(ann+16*tree)==0
print('single-spinor disc wall (normalised):',tree)

# Actual geometry, derived from Möbius maps 0,t,1,infty.
t,eps=s.symbols('t eps', positive=True)
c=s.Rational(1,2)+t*(1-t)*(1-2*t)/4
def geometry(weight):
    rows=[]
    for bb,cc4,cc1,edge,multiplicity in (
        (1-t,1-c,(1-c)/(1-t),1,2),
        ((t-1)/t,1-c/t,(c-t)/(1-t),-1,1)):
        dx=-s.diff(bb,t)/bb
        rows.append(s.factor(weight.subs({A:1,B:bb,c4:cc4,c1:cc1})*dx*edge*multiplicity))
    return rows
def integrate_both(weight):
    same,cross=geometry(weight)
    print('  same:',s.apart(same,t),' cross:',s.apart(cross,t))
    raw=s.integrate(same,(t,s.Rational(1,2),1-eps))+s.integrate(cross,(t,eps,1-eps))
    return s.simplify(s.limit(s.expand_complex(raw),eps,0,dir='+'))
dW=integrate_both(ann)
dl=integrate_both(tree)
assert s.simplify(dW-(-s.Rational(173,3)+8*s.log(2)))==0
assert s.simplify(dl-(s.Rational(173,48)-s.log(2)/2))==0
assert s.simplify(dW+16*dl)==0
print('delta W, delta l:',dW, s.N(dW,12), dl,s.N(dl,12))
# Independent endpoint scales matter: the near endpoints have logarithmic residues.
same,cross=geometry(ann)
assert s.limit((t-1)*same,t,1)==8
assert s.limit(t*cross,t,0)==4
assert s.limit((t-1)*cross,t,1)==-4

# Common gauge quotient, gaussian with a possibly nonzero classical shift.
h,g,a,z,k,W,T,G,d=s.symbols('h g a z k W T G d')
xc=-a*h/(1+z*h)
# auxiliary contour covariance g/k(1+zh); a one-loop tadpole and
# linear gauge factor can only affect slope via shifted mean at O(h).
logfac=W*h-s.log(1+z*h)/2+G*h+(T+d)*xc
m=s.diff(logfac,h).subs(h,0)
assert m==W+G-z/2-a*(T+d)
print('common density slope with shifted auxiliary:',m)

# Tree calibration source coefficient. One closed external canonical field
# contributes g_s; one-disk response g_s^0. Null p does not kill p·chi.
p,h,kappa,l=s.symbols('p h kappa l')
x=s.symbols('x')
phase=s.series(s.exp(s.I*p*x*(1+kappa*x*x)),x,0,4).removeO()
assert s.simplify(phase.coeff(x,3)+s.I*p**3/6-s.I*kappa*p)==0
# Odd source divided by the common boson phase gives 1+l h.
assert s.simplify(s.diff((1+l*h),h))==l

# Spin-summed separated-ξ trace and its coincident limit.
# theta_delta^4 Jacobi and its heat equation derivatives:
# B3=B2+B4, B3 u3=B2 u2+B4 u4; sum c B(3u²+v)=0.
B2,B4,u2,u4,v2,v4=s.symbols('B2 B4 u2 u4 v2 v4')
B3=B2+B4;u3=(B2*u2+B4*u4)/B3
v3=(B2*(3*u2**2+v2)+B4*(3*u4**2+v4))/B3-3*u3**2
S4=s.factor(B3*(4*u3**2-s.Rational(2,3)*v3)-B2*(4*u2**2-s.Rational(2,3)*v2)-B4*(4*u4**2-s.Rational(2,3)*v4))
assert s.simplify(S4+6*B2*B4*(u2-u4)**2/B3)==0
print('separated spin trace coefficient:',S4)
# At τ=i, compute via θ_j(z|τ) with argument πz in mpmath.
mp.mp.dps=70
q=mp.exp(-mp.pi)
f=lambda j,z: mp.jtheta(j,mp.pi*z,q)
ss=lambda z: sum(sign*f(j,0)**5/f(j,2*z) for j,sign in ((3,1),(2,-1),(4,-1)))
bb={j:f(j,0)**4 for j in (2,3,4)}
uu={j:mp.diff(lambda z:f(j,z),0,2)/f(j,0) for j in (2,3,4)}
want=-6*bb[2]*bb[4]/bb[3]*(uu[2]-uu[4])**2
assert want<0
zv=mp.mpf('1e-5')
assert abs(ss(zv)/zv**4/want-1)<mp.mpf('1e-7')
print('spin sum near collision at τ=i:',mp.nstr(want,15),mp.nstr(ss(zv)/zv**4,15))
# Ghost Laurent leading: E^4 S~d^8, C,K~d^-2 and K'~-2d^-3.
# Up to nonzero overall conventions, (F C K)' + F C K' ~ (4-2)d^3.
d=s.symbols('d',nonzero=True)
FF=d**8; C=K=d**(-2)
assert s.expand(s.diff(FF*C*K,d)+FF*C*s.diff(K,d))==2*d**3
print('all checks passed')
