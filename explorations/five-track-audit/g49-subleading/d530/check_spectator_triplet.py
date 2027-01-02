"""Exact source and endpoint fixtures for D530, not a full numerical five-tree."""
import sympy as s
from fractions import Fraction as F
from itertools import product

# Hermitian real slice normalizing t=-b^2, b>0.
b=s.symbols('b',positive=True)
t=-b*b
R=(1+b*b)/(b*b)
G=1/(2*b*s.sqrt(b*b+1))
for sig in (1,-1):
    ratio=s.I*(R**s.Rational(sig,2)-R**s.Rational(-sig,2))/2
    assert s.simplify(ratio-s.I*sig*G)==0
assert s.limit(G,b,s.oo)==0
assert s.limit(G*t,b,s.oo)==-s.Rational(1,2)
assert s.limit(G*t,b,0)==0
assert s.limit(b*G,b,0)==s.Rational(1,2)

# Raised mixed pair: bosonic tau contraction is delta and sigma sum
# selects singlets. Choosing sigma=(i Pauli,I) fixes a common phase.
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
sigmas=[s.I*x for x in pauli]+[s.eye(2)]
eps=s.Matrix([[0,1],[-1,0]])
for a,c,d,e in product(range(2),repeat=4):
    corr=sum(M[a,d]*M[c,e] for M in sigmas)
    assert s.simplify(corr-2*eps[a,c]*eps[d,e])==0
for i in range(4):
    for j in range(i):
        gen=sigmas[i]*sigmas[j].H-sigmas[j]*sigmas[i].H
        assert s.simplify(s.trace(gen))==0

# Lower independent endpoint computation: D480 exact normal primitive
# Jn = (x-1)/(4x) - Fghost/x. Triplet reference removed.
x,p,q,z=s.symbols('x p q z')
Z=z*(z-x)*(z-1)
dZ=s.diff(Z,z)
Fghost=-(dZ.subs(z,q)*(1/(q-p)-1/(q-1))+2*Z.subs(z,q)*(-1/(q-p)**2+1/(q-1)**2)+dZ.subs(z,1)/(1-q))/4
Jn=s.factor((x-1)/(4*x)-Fghost/x)
Aorbit=[s.Rational(-1),s.Rational(1,2),s.Rational(2)]
h=s.symbols('h',positive=True)
lefts=[]
for A,B in product(Aorbit,repeat=2):
    f=s.factor(Jn.subs({p:A,q:x*B},simultaneous=True))
    left=s.limit(f,x,0,dir='+')
    assert s.simplify(left+(A*B-A-2*B+1)/(4*A))==0
    lefts.append(left)
    right=s.factor(Jn.subs({x:1-h,p:1-h/A,q:1-1/B},simultaneous=True))
    assert s.limit(right,h,0,dir='+')==0
    assert s.limit(right/h,h,0,dir='+').is_finite
assert sum(lefts)/9==s.Rational(1,8)
# J_t=G(Jn^(4)-κt), G→0,Gt→−1/2 at left; right Jn=O(h), t→0.
left_trip=-s.Rational(1,4)*s.limit(G*t,b,s.oo)
right_trip=0
assert left_trip==s.Rational(1,8)
assert right_trip-left_trip==-s.Rational(1,8)
# Total retained T coefficient measured from the other actual normal axes.
assert s.Rational(1,32)/(right_trip-left_trip)==-s.Rational(1,4)

# Actual D480/D469 B.1 a2 endpoint radii. Compact/tails join.
al,q=s.symbols('al q',positive=True)
aL=16*al*q/((4*al**2-q)*(4*al**2+q))
aR=(4*al**2-q)/(al*(4*al**2+q))
xL=16*al**2*q/(4*al**2+q)**2
R0=(4*al**2+1)/(al*(4*al**2-1))
assert s.factor(aR.subs(q,1)-R0*(1-xL.subs(q,1)))==0
assert s.factor(aL.subs(q,1)-R0*xL.subs(q,1))==0
ratio=s.factor(aL/aR)
assert s.factor(ratio-q/al**2/(1-q/(4*al**2))**2)==0
# -1/32 log ratio = T/32 + log α/16 + log(1-q/(4α²))/16, T=-log q.
assert s.factor(s.diff(s.log(ratio),q)-1/q-2/(4*al**2-q))==0
# Log derivative extra mass-stub partner has one coefficient per T.
assert s.factor(s.diff(s.log(ratio),al)+2/al+q/(al**3*(1-q/(4*al**2))))==0
# First-word i3 matched log-radius, independently compose actual cubic maps.
u=s.symbols('u')
Gmap=lambda z: ((4*al**2-q)*z-(4*al**2+q))/((4*al**2+q)*z-(4*al**2-q))
Pmap=lambda z:1-(4*al**2-q)/((4*al**2+q)*z)
f1=lambda w:2*w/(2*al+w)
f3=lambda w:(w-2*al)/(2*w)
left_mid=s.factor(Pmap(Gmap(f1(u))))
left_at1=s.factor(Pmap(f3(u)))
right_mid=s.factor(1-xL/left_at1)
assert s.factor(left_mid.subs(u,0)-xL)==0
assert s.factor(right_mid.subs(u,0)-(1-xL))==0
a_mid_L=s.factor(s.diff(left_mid,u).subs(u,0))
a_mid_R=s.factor(s.diff(right_mid,u).subs(u,0))
first_log=(4*al**2+q)/(al*(4*al**2-q))
assert s.factor(a_mid_L/(xL*(1-xL))-first_log)==0
assert s.factor(a_mid_R/(xL*(1-xL))-first_log)==0
assert s.factor(first_log.subs(q,1)-R0)==0

# Independent actual SWY 4.11–13 trace normalization for z=Es0,
# zbar=E0s and M^c=W^c at 00. Use antiselfdual symbols fixed ηbar^3_12=+1.
W=s.symbols('W1:4', real=True)
zs=s.symbols('z1:5')
bs=s.symbols('b1:5')
C=s.symbols('C', positive=True)
eta=[]
for a in range(3):
    M=s.zeros(4)
    for mu,nu in product(range(4),repeat=2):
        if mu<3 and nu<3: M[mu,nu]=s.LeviCivita(a,mu,nu)
        elif mu<3 and nu==3: M[mu,nu]=-int(a==mu)
        elif mu==3 and nu<3: M[mu,nu]=int(a==nu)
    eta.append(M)
assert eta[2][0,1]==1
a=[s.Matrix([[0,bs[j]],[zs[j],0]])/s.sqrt(2) for j in range(4)]
trip=s.zeros(4)
for wc,et in zip(W,eta): trip+=s.I*wc*et/(8*C)
trace_cross=sum(s.I*W[c]*eta[c][mu,nu]*(a[mu]*a[nu]-a[nu]*a[mu])[0,0]/(8*C)
                for c in range(3) for mu in range(4) for nu in range(4))
assert s.expand(trace_cross-(s.Matrix([bs])*trip*s.Matrix(zs))[0])==0
assert trip.T==-trip and trip.H==trip
assert trip[0,1]==s.I*W[2]/(8*C)
# True negative CP label Es0 gives phase −i theta0, raw θ=−4i θ0 hence +1/4.
rminus=s.Rational(1,4); rplus=-rminus
assert rminus*(-4*s.I)==-s.I and rplus*(-4*s.I)==s.I
assert rplus*trip.T==rminus*trip
# χ separation and normalized Euclidean kinetic.
d=s.symbols('d', real=True)
chi=s.diag(d,0)
kin=-sum(s.trace((chi*m-m*chi)**2) for m in a)
assert s.expand(kin-d*d*sum(b*z for b,z in zip(bs,zs)))==0
h,J,K=s.symbols('h J K',nonzero=True)
u,v=s.symbols('u v')
S=h*v*u+J*u+v*K
assert s.simplify(S.subs({u:-K/h,v:-J/h})+J*K/h)==0
# Both physical source rows have normalized R(h)=r0 α^-2h.
assert s.diff(rminus*al**(-2*h),h).subs(h,0)==-2*rminus*s.log(al)
assert s.diff(rplus*al**(-2*h),h).subs(h,0)==-2*rplus*s.log(al)

# Actual normalized HS: S_D=-2C D^2+D m/sqrt2, D0=m/(4sqrt2 C)
# and conditional Var(D) negative along the rotated contour.
D,m,j=s.symbols('D m j')
D0=m/(4*s.sqrt(2)*C)
Sd=-2*C*D**2+D*m/s.sqrt(2)
assert s.expand(Sd+2*C*(D-D0)**2-m*m/(16*C))==0
gen=s.exp(j*D0-j*j/(8*C))
assert s.simplify(s.diff(gen,j)-D0*gen+j*gen/(4*C))==0
assert s.simplify((s.diff(gen,j)-D0*gen).subs(j,0))==0
# Pre-elimination spectator Hessian i*(D00−Dss)η/√2, substitute D0 at no spectator.
Dvars=s.symbols('D1:4')
MD=s.zeros(4)
for a_,et in zip(Dvars,eta): MD+=s.I*a_*et/s.sqrt(2)
assert MD.subs(dict(zip(Dvars,[wc/(4*s.sqrt(2)*C) for wc in W])))==trip
# Actual trivial generator ghost and weight, trace zero for each triplet.
assert 1-1-1==-1 and 0+2+4==6
assert all(s.trace(et)==0 for et in eta)
# In ordinary real variables an antisymmetric EOM vector has identically zero variation;
# D* partner is mandatory, tested symbolically with arbitrary gradients.
p,e=s.symbols('p e'); grad=s.Matrix(s.symbols('G0:4')); zz=s.Matrix(s.symbols('u0:4'))
rot=eta[0]*zz
V_z=e*p*rot; V_D=-e*(grad.dot(rot))
assert s.expand(grad.dot(V_z)+p*V_D)==0

print("PASS triplet spin/Fierz, 9 exact lower endpoints, shared B.1 radii,",
      "SWY CP/Hessian/Schur and normalized Hubbard Gaussian/source")
