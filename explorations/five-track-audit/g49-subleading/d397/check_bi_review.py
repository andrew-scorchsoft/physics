"""Independent hostile check; no imports from the prior BI calculations."""
import mpmath as mp
import sympy as sp
mp.mp.dps=45
one=mp.mpf(1)
half=one/2
C=lambda s: mp.coth(s/2)
f=lambda s: 1/(2*mp.sinh(s/2)**2)
W=lambda x,y: C(x)+C(y)-C(x+y)
# New asymmetric shape with regular matching endpoint tangents and unequal radii.
q=lambda t: (t*(1-t)/2 + mp.mpf('.31')*(3*t**2-2*t**3)
             + mp.mpf('.4')*t**2*(1-t)**2*(2*t-1))
R=lambda t: mp.exp(q(t))
qp=lambda t: (1-2*t)/2+mp.mpf(".31")*(6*t-6*t*t)+mp.mpf(".4")*(2*t*(1-t)*(1-2*t)*(2*t-1)+2*t*t*(1-t)**2)
rho=lambda t: 1/R(t)
P1=(0,half,half)
P2=(half,half,0)
moved=(mp.mpf('.17'),mp.mpf('.25'),mp.mpf('.58'))
def forms(x,y,dx,dy,fun=C):
    c,d,e=fun(x),fun(y),fun(x+y)
    return (e*dx-c*(dx+dy),d*dx-c*dy,-e*dy+d*(dx+dy))
def arc(t,rad,der,fun=C):
    return forms((1-t)*rad,t*rad,(1-t)*der-rad,t*der+rad,fun)
def dot(w,v):
    return sum(a*b for a,b in zip(w,v))
def subtract(w,v):
    return tuple(a-b for a,b in zip(w,v))
def flat(s):return 2/s
# Evaluate the pair finite parts directly in radial coordinates, cutting each
# separation individually (no Stokes assumption in this calculation).
def inside(eps,rr):
    a=mp.findroot(lambda t: t*rr(t)-eps, (eps/rr(0)*mp.mpf('.95'),eps/rr(0)*mp.mpf('1.05')))
    b=mp.findroot(lambda t:(1-t)*rr(t)-eps,(1-eps/rr(1)*mp.mpf('1.05'),1-eps/rr(1)*mp.mpf('.95')))
    def val(k,t):return 2*mp.log(k(t)*rr(t)/eps)/k(t)**2
    return (mp.quad(lambda t:val(lambda x:x,t),[a,mp.sqrt(eps),half,1])
            +mp.quad(lambda t:val(lambda x:1-x,t),[0,half,1-mp.sqrt(eps),b])
            +mp.quad(lambda t:2*mp.log(rr(t)/eps),[0,1])
            -2*(rr(0)+rr(1))/eps)
# Closed ellipse chord density provides an exact standalone check.
eps=mp.mpf('1e-9')
ep=inside(eps,lambda t: 1/mp.sqrt(1-t+t*t))
assert abs(ep+mp.pi*mp.sqrt(3))<mp.mpf('1e-7'),ep
# Triangle has a logarithmic failure with the advertised subtraction.
tri=inside(eps,lambda t:one)
tri2=inside(eps/10,lambda t:one)
assert abs(tri2-tri+2*mp.log(10))<mp.mpf('1e-6')
print("ellipse finite part",mp.nstr(ep,15),"triangle extra divergence",mp.nstr(tri2-tri,12))
K=(1-mp.quad(lambda t:(1+1/(1-t)**2)*q(t),[0,half])
     -mp.quad(lambda t:(1+1/t**2)*q(t),[half,1])+3*q(half))
# NS wall evaluated directly from the alpha forms.
nswall=mp.quad(lambda t:dot(P1,arc(t,R(t),R(t)*qp(t),flat)),[0,half])+mp.quad(lambda t:dot(P2,arc(t,R(t),R(t)*qp(t),flat)),[half,1])
ns=nswall-inside(eps,R)
assert abs(ns-K)<mp.mpf('1e-6'),(ns,K)
# Independent exact radial primitive: integrate r/sinh^2(kr/2), via
# integration by parts. Explicit finite endpoints, so no small-blob asymptotic assumed.
B=lambda z: z*(C(z)-1)-2*mp.log(-mp.expm1(-z))
for k in [half,one]:
    z=mp.mpf('.22')
    assert abs(mp.quad(lambda r:r*f(k*r),[z,1,10,mp.inf])-B(k*z)/k**2)<mp.mpf('1e-35')
delta=mp.mpf('2e-6')
a=mp.mpf('22')
M=lambda t:delta*R(t)
def bulk(t,w,lo,hi=None):
    s=0
    for weight,k in zip(w,(t,one,1-t)):
        if weight:
            s+=weight*(B(k*lo)-(0 if hi is None else B(k*hi)))/k**2
    return s
rr=mp.quad(lambda t:bulk(t,P1,M(t)),[0,half])+mp.quad(lambda t:bulk(t,P2,M(t)),[half,1])
# Exact antiderivative of line. The sign is fixed by alpha(P2)-alpha(P1).
primitive=lambda r: -4*mp.log(mp.sinh(r/4))+mp.log(mp.sinh(r/2))
rr+=primitive(4*a)-primitive(M(half))+2*a
assert abs(rr-K)<mp.mpf('1e-8'),(rr,K)
# Move an interior patch. Integrate bulk difference and old/new walls directly
# on each part, rather than substituting the closed blob arc formula.
tl,tr,r0=mp.mpf('.22'),mp.mpf('.74'),mp.mpf('1.93')
def patch_segment(l,h,bas):
    d=subtract(moved,bas)
    db=mp.quad(lambda t:bulk(t,d,M(t),r0),[l,h])
    # Along each constant t radial segment: dx=(1-t)dr, dy=t dr.
    radial=lambda t,r: dot(d,forms((1-t)*r,t*r,1-t,t))
    # Orientation of R jump signs from region's exterior. Opposite sign on left/right.
    left=mp.quad(lambda r:radial(l,r),[M(l),mp.mpf('.01'),r0])
    right=mp.quad(lambda r:radial(h,r),[M(h),mp.mpf('.01'),r0])
    outer=mp.quad(lambda t:dot(d,arc(t,r0,0)),[l,h])
    full=db+left+outer-right
    innerflat=mp.quad(lambda t:dot(d,arc(t,R(t),R(t)*qp(t),flat)),[l,h])
    assert abs(full-innerflat)<mp.mpf('1e-8'),(full,innerflat)
    assert abs(db-left-outer+right-innerflat)>mp.mpf('.1')
    return full
patch=patch_segment(tl,half,P1)+patch_segment(half,tr,P2)
print("new skew shape NS, R, K, patch shift",*[mp.nstr(x,13) for x in (ns,rr,K,patch)])
# Exact sign check with no minimization, independent rational arithmetic.
A,Bb,D,P=sp.symbols('A B D P',nonzero=True)
S=lambda a,b:(a+b)/(2*(b-a))
J=lambda a,b:a*b/(a-b)**2
w=lambda a,b,c:S(a,b)-S(a,c)+S(b,c)
F=(D-Bb)*(P-A)/((Bb-A)*(D-P))
O=-w(A,Bb,D)*F
dO=-A*sp.diff(O,A)-Bb*sp.diff(O,Bb)
dF=P*sp.diff(F,P)
G=w(A,Bb,P)*J(D,P)*(P-A)*(P-Bb)/(P*(Bb-A))
assert sp.expand(sp.together(J(A,D)+dO-G+w(A,Bb,D)*dF).as_numer_denom()[0])==0
fixture={A:2,Bb:3,D:7,P:11}
for i,j in [(1,1),(-1,1),(-1,-1)]:
    assert (J(A,D)+dO-i*G-j*w(A,Bb,D)*dF).subs(fixture)!=0
print("rational PCO sign identity and wrong-sign controls pass")
# Finite-chain Stokes test with a genuine kink and a nonzero singular collision.
# N obeys a nonconstant polynomial density; g has a regular O(s) remainder.
c=lambda s: 2+s*s/2 if s<=1 else mp.mpf('2.5')+mp.mpf('1.5')*(s-1)
dc=lambda s:s if s<1 else mp.mpf('1.5')
L=mp.mpf(2); U=mp.mpf(5); e=mp.mpf('1e-5')
N=lambda x: 1+x*x
g=lambda s,x:-C(s)*N(x)+s*x
ig=lambda s,lo:-C(s)*(U+U**3/3-lo-lo**3/3)+s*(U**2-lo**2)/2
bulkS=lambda s:f(s)*(U+U**3/3-c(s)-c(s)**3/3)+(U**2-c(s)**2)/2
wallS=lambda s:g(s,c(s))*dc(s)
lhs=mp.quad(lambda s:bulkS(s)-wallS(s),[e,1,L])
rhs=ig(L,c(L))-ig(e,c(e))
assert abs(lhs-rhs)<mp.mpf('1e-32'), (lhs,rhs)
assert abs(mp.quad(lambda s:bulkS(s)+wallS(s),[e,1,L])-rhs)>1
counter=C(e)*(U+U**3/3-c(0)-c(0)**3/3)
# Lower endpoint contribution + collision subtractor tends to zero.
assert abs(-ig(e,c(e))-counter)<mp.mpf('.001')
print("annulus finite chain and continuous kink sign pass")
