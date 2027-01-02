"""D532 exact finite BV/phase-patch fixtures; no physical period inference."""
import sympy as s
x,y,z,t,L,h,a,m,n,b,q=s.symbols('x y z t L h a m n b q', real=True)
J=s.Matrix([[0,-1],[1,0]])
# Real normalization for arbitrary Hermitian two-complex mass.
J4=s.diag(J,J)
W=s.Matrix([x+s.I*y,z+s.I*t]); X=s.Matrix([x,y,z,t])
M=s.Matrix([[h,m+s.I*n],[m-s.I*n,a]])
S=s.expand((s.conjugate(W).T*M*W)[0])
grad=s.Matrix([s.diff(S,v) for v in X])
v=-L*J4*grad
assert s.expand(v[0]+s.I*v[1]+2*L*s.I*(M*W)[0])==0
assert s.expand(v[2]+s.I*v[3]+2*L*s.I*(M*W)[1])==0
assert s.expand(grad.dot(J4*grad))==0
u=x*x+y*y+z*z+t*t
weights=((x*x+y*y)/u,(z*z+t*t)/u)
assert s.simplify(sum(weights)-1)==0
assert s.factor(s.diff(weights[0],x)/x+s.diff(weights[1],z)/z-2/u)==0
# Formal angular and source polynomial: transformation including partition is
# a total derivative. Only coefficients of barc*c enter after Berezin.
phi=1+x*z+y*t+(x*x+y*y-2*z*z-2*t*t)**2
rho=phi*s.exp(-h*u-a*u*u-S)
for theta,xx in zip(weights,(x,z)):
    frozen=L*theta*s.diff(rho,xx)
    transport=L*s.diff(theta,xx)*rho
    assert s.expand(frozen+transport-L*s.diff(theta*rho,xx))==0
# Exterior parity and canonical active sign of K, with basis c,barc,x*,y*.
def mul(A,B):
    out={}
    for I,v in A.items():
        for Jj,w in B.items():
            if set(I)&set(Jj): continue
            sg=(-1)**sum(i>j for i in I for j in Jj)
            key=tuple(sorted(I+Jj))
            out[key]=s.expand(out.get(key,0)+sg*v*w)
    return {k:v for k,v in out.items() if v!=0}
def leftdiff(A,i):
    return {tuple(j for j in k if j!=i):(-1)**k.index(i)*v
            for k,v in A.items() if i in k}
c,bc,xstar,ystar=[{(j,):s.Integer(1)} for j in range(4)]
# K=(c/2) L*x*Jx* = -L c x* y*.
K={k:-L*v for k,v in mul(c,mul(xstar,ystar)).items()}
Dx=leftdiff(K,2); Dy=leftdiff(K,3)
assert Dx=={(0,3):L} and Dy=={(0,2):-L}
# On x*=0,y*=barc, δx=L c barc=-L barc c.
# Basis ordered c,barc: coefficient L; ∫barc c=-1 -> ∫c barc=+1.
assert Dx=={(0,3):L}
assert mul(bc,bc)=={}
# Source force and sign: δR=-Ω grad, vanishes iff forced gradient zero.
B=s.Matrix([b,q]); Z=s.Matrix([x,y]); Sp=h*(x*x+y*y)
gp=s.Matrix([s.diff(Sp,v) for v in Z])
assert (-L*J*(gp+B)).subs({b:-gp[0],q:-gp[1]})==s.zeros(2,1)
# SWY u^4 saturation, R^6 gaussian, leading F^j marks:
# quotient radial power u^(1+4-3+j). Inverse-u moments.
r=[]
for j in (0,2,4):
    p=1+4-3+j
    assert p>=2
    inv=s.simplify(2*s.gamma(s.Rational(p,2))/s.gamma(s.Rational(p+1,2)))
    r.append(inv)
assert r==[4/s.sqrt(s.pi),8/(3*s.sqrt(s.pi)),32/(15*s.sqrt(s.pi))]
assert [s.simplify(v/r[0]) for v in r]==[1,s.Rational(2,3),s.Rational(8,15)]
print("PASS D532 Hermitian real gradient, active parity, angular partition and exact SWY radial/force fixtures")
