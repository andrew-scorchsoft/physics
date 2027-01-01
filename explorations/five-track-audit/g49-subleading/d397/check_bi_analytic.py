"""D397 independent analytic audit of D390's matched three-chi constants."""
import sympy as s
import mpmath as m
m.mp.dps=45
x,y,t,q=s.symbols('x y t q',positive=True)
C=s.Function('C')
r=x+y
alpha=[s.Matrix([C(r)-C(x),-C(x)]),s.Matrix([C(y),-C(x)]),s.Matrix([C(y),C(y)-C(r)])]
beta=s.Matrix([C(y)+C(r)/2,-C(x)-C(r)/2])
d=lambda A:s.diff(A[1],x)-s.diff(A[0],y)
# Compare using explicit hyperbolic functions to avoid derivative Subs ambiguity.
replace=lambda A:A.subs({C(x):s.coth(x/2),C(y):s.coth(y/2),C(r):s.coth(r/2)})
F=[1/(2*s.sinh(y/2)**2),1/(2*s.sinh(r/2)**2),1/(2*s.sinh(x/2)**2)]
assert s.simplify(d(replace(beta))-sum(F))==0
for i,A in enumerate(alpha):
    assert s.simplify(d(replace(A))-sum(F)+F[i])==0
W=C(x)+C(y)-C(r)
assert alpha[0]-alpha[1]==s.Matrix([-W,0])
assert alpha[2]-alpha[1]==s.Matrix([0,W])
# Pullback on a flat blob r=R(t), q=d(log R)/dt, setting R=1 by homogeneity.
R=s.symbols('R',positive=True)
bound={x:R*(1-t),y:R*t}
dr=s.Matrix([R*((1-t)*q-1),R*(t*q+1)])
flat=lambda A:A.subs({C(x):2/x,C(y):2/y,C(r):2/r}).subs(bound)
a1=1/(1-t)-(1-t);a2=t-1/t
for Wf,a in [((alpha[1]+alpha[2])/2,a1),((alpha[0]+alpha[1])/2,a2)]:
    assert s.simplify((flat(Wf-beta).dot(dr))-(1+1/(t*(1-t))+a*q))==0
print('Independent oriented primitive, wall and flat angular identities PASS')
# All three sectors.
rho=lambda t:m.sqrt(1-t+t*t)
rho2=lambda t:rho(t)*(1+m.mpf('.9')*(1-t)**2*t*t*(m.mpf('1.3')*(1-t)-t))
P1=(m.mpf(0),m.mpf('.5'),m.mpf('.5'))
P2=(m.mpf('.5'),m.mpf('.5'),m.mpf(0))
wm=tuple(map(m.mpf,('.2','.1','.7')))
mid=m.mpf('.45')/(1+m.mpf('.45'))
def K(rho):
    return 1+m.quad(lambda t:(1+1/(1-t)**2)*m.log(rho(t)),[0,m.mpf('.5')])+m.quad(lambda t:(1+1/t**2)*m.log(rho(t)),[m.mpf('.5'),1])-3*m.log(rho(m.mpf('.5')))
def warp(t,w):
    # Independent pullback of alpha-beta under flat homogeneous rescaling.
    RR=1/rho(t); dd=-(2*t-1)/(2*(1-t+t*t))
    X,Y=RR*(1-t),RR*t
    dx,dy=RR*((1-t)*dd-1),RR*(t*dd+1)
    A=[2/RR*dx-2/X*(dx+dy),2/Y*dx-2/X*dy,-2/RR*dy+2/Y*(dx+dy)]
    return sum(p*a for p,a in zip(w,A))
def patch(t,old):
    d1,d3=wm[0]-old[0],wm[2]-old[2]
    q=-(2*t-1)/(2*(1-t+t*t))
    return 2*(1/(1-t)+1/t-1)*(d1+d3+(-d1*(1-t)+d3*t)*q)
dp=m.quad(lambda t:patch(t,P1),[mid,m.mpf('.5')])+m.quad(lambda t:patch(t,P2),[m.mpf('.5'),1-mid])
# Exact ellipse pair FP from independently parameterised pair-length slices:
# L(s)=sqrt(4-3s²) to smax=2/sqrt(3).
smax=2/m.sqrt(3)
Iinside=m.quad(lambda u:-6/(m.sqrt(4-3*u*u)+2),[0,1,smax])-4/smax
assert abs(Iinside+m.sqrt(3)*m.pi)<m.mpf('1e-35')
wall=m.quad(lambda t:warp(t,P1),[m.mpf('1e-20'),m.mpf('.5')])+m.quad(lambda t:warp(t,P2),[m.mpf('.5'),1-m.mpf('1e-20')])
assert abs(wall-Iinside-K(rho))<m.mpf('1e-16')
wall3=m.quad(lambda t:warp(t,P1),[m.mpf('1e-20'),mid])+m.quad(lambda t:warp(t,wm),[mid,1-mid])+m.quad(lambda t:warp(t,P2),[1-mid,1-m.mpf('1e-20')])
assert abs(wall3-Iinside-K(rho)-dp)<m.mpf('1e-16')
# Verify scale invariance and endpoint slopes.
for rfun in (rho,rho2):
    assert abs(K(lambda t:7*rfun(t))-K(rfun))<m.mpf('1e-40')
    assert abs(m.diff(lambda t:m.log(rfun(t)),0)+m.mpf('.5'))<m.mpf('1e-40')
    assert abs(m.diff(lambda t:m.log(rfun(t)),1)-m.mpf('.5'))<m.mpf('1e-40')
print('Original pair finite part for ellipse and independently integrated NS wall PASS')
# Exact finite delta radial primitive rounded only at mp precision.
def B(v): return v*(m.coth(v/2)-1)-2*m.log(-m.expm1(-v))
def C1(v): return m.coth(v/2)
def primitive(v): return 8*m.log(m.sinh(v/4))-2*m.log(m.sinh(v/2))
def ramond(rfun,del_,a):
    V=lambda t:del_/rfun(t)
    bulk=m.quad(lambda t:(B(V(t))+B((1-t)*V(t))/(1-t)**2)/2,[0,m.mpf('.5')])+m.quad(lambda t:(B(t*V(t))/t**2+B(V(t)))/2,[m.mpf('.5'),1])
    wall=-(primitive(4*a)-primitive(V(m.mpf('.5'))))/2+2*a
    return bulk+wall
for rfun in (rho,rho2):
    for de in (m.mpf('.0001'),m.mpf('.00001')):
        a=m.mpf(12)
        correction=-4*m.log1p(-m.exp(-2*a))+m.log1p(-m.exp(-4*a))
        val=ramond(rfun,de,a)-correction
        assert abs(val-K(rfun))<2*de**2
print('Independent exact finite-blob R radial + wall convergence PASS')
# Verify finite-patch change using direct changed R exterior bulk plus three
# edges and subtraction of old internal vertical, rather than Stokes formula.
def ramond_patch(delta,r0):
    def shift(t,old):
        ks=(t,m.mpf(1),1-t); vr=delta/rho(t)
        return sum((new-oo)*(B(k*vr)-B(k*r0))/k**2 for new,oo,k in zip(wm,old,ks))
    bulk=m.quad(lambda t:shift(t,P1),[mid,m.mpf('.5')])+m.quad(lambda t:shift(t,P2),[m.mpf('.5'),1-mid])
    W=lambda r,t:C1(r*t)+C1(r*(1-t))-C1(r)
    # Δα radial coefficient, at fixed t
    dcoef=lambda t,old:-(wm[0]-old[0])*(1-t)+(wm[2]-old[2])*t
    left=m.quad(lambda r:W(r,mid)*dcoef(mid,P1),[delta/rho(mid),r0])
    right=-m.quad(lambda r:W(r,1-mid)*dcoef(1-mid,P2),[delta/rho(1-mid),r0])
    internal=-m.quad(lambda r:W(r,m.mpf('.5'))/2*(-1),[delta/rho(m.mpf('.5')),r0]) # remove original −W/2 line
    outer=m.quad(lambda t:W(r0,t)*r0*(wm[0]-P1[0]+wm[2]-P1[2]),[mid,m.mpf('.5')])+m.quad(lambda t:W(r0,t)*r0*(wm[0]-P2[0]+wm[2]-P2[2]),[m.mpf('.5'),1-mid])
    return bulk+left+right+internal+outer
for rr in (m.mpf('.7'),m.mpf('1.7'),m.mpf('2.2')):
    de=m.mpf('.00001')
    assert abs(ramond_patch(de,rr)-dp)<2*de**2
print('Independent actual R wedge bulk and all edge signs PASS')
for i,k in enumerate((K(rho),K(rho2),K(rho)+dp),1):print(i,m.nstr(k,28))
print('Mismatched section control:',m.nstr(4*dp,20))
print('All exact reduced collision identity tests PASS.')
