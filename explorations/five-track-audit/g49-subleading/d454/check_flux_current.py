"""Exact D454 finite-angle primary-current, DBI and conditional frame checks."""
import sympy as s

nu, eps, alpha = s.symbols("nu eps alpha", real=True, positive=True)
z=s.symbols("z",positive=True)
K=-alpha*z**(nu-1)/(2*(z-1))
Kbar=-alpha*z**(-nu)/(2*(z-1))
D1=s.simplify(s.limit(K+alpha/(2*(z-1)),z,1,dir="+"))
D2=s.simplify(s.limit(Kbar+alpha/(2*(z-1)),z,1,dir="+"))
assert s.simplify(D1-alpha*(1-nu)/2)==0
assert s.simplify(D2-alpha*nu/2)==0
# Alternative full radial oscillator subtraction shifts only the symmetric part.
osc=-alpha/(2*z*(z-1))
assert s.simplify(s.limit(K-osc,z,1,dir="+")-D1+alpha/2)==0
assert s.simplify(s.limit(Kbar-osc,z,1,dir="+")-D2+alpha/2)==0
C=s.Matrix([[1,s.I],[1,-s.I]])/s.sqrt(2)
Dcomplex=s.Matrix([[0,D1],[D2,0]])
D=(C.inv()*Dcomplex*C.inv().T).subs(nu,s.Rational(1,2)+eps).applyfunc(s.simplify)
assert s.simplify(D[0,1]+s.I*alpha*eps/2)==0 and D[1,0]==-D[0,1]
theta,k1,k2,e1,e2,spin=s.symbols("theta k1 k2 e1 e2 spin",real=True)
k=s.Matrix([k1,k2]); e=s.Matrix([e1,e2])
orb=-(e.T*(4*s.cos(theta)**2)*D*k)[0]
spin_current=2*s.I*alpha*(eps+spin)*s.cos(theta)**2*(k1*e2-k2*e1)
# Project transverse symmetric piece separately.
antisym_orb=-(e.T*(4*s.cos(theta)**2)*((D-D.T)/2)*k)[0]
assert s.simplify(antisym_orb+spin_current-2*s.I*alpha*spin*s.cos(theta)**2*(k1*e2-k2*e1))==0
# Self exponential symmetric constant: agrees with Pesando at twist half.
reg=alpha*(-s.digamma(nu)-s.digamma(1-nu)-2*s.EulerGamma)/4
assert s.simplify(reg.subs(nu,s.Rational(1,2))-alpha*s.log(2))==0
assert s.simplify(reg.subs(nu,1-nu)-reg)==0

# Spin weight ladder and boundary phases.
qplus=s.Matrix([eps+s.Rational(1,2),-eps-s.Rational(1,2)])
qminus=s.Matrix([eps-s.Rational(1,2),-eps+s.Rational(1,2)])
assert qplus-qminus==s.Matrix([1,-1])
sig=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
Jp=(sig[0]+s.I*sig[1])/2; Jm=(sig[0]-s.I*sig[1])/2
angle=s.symbols("angle",real=True); U=s.diag(s.exp(s.I*angle/2),s.exp(-s.I*angle/2))
assert (U*Jp*U.inv()-s.exp(s.I*angle)*Jp).applyfunc(s.simplify)==s.zeros(2)
assert (U*Jm*U.inv()-s.exp(-s.I*angle)*Jm).applyfunc(s.simplify)==s.zeros(2)

# DBI Hessian for arbitrary six fluctuation components.
f,xi=s.symbols("f xi",real=True)
b12,b13,b14,b23,b24,b34=s.symbols("b12 b13 b14 b23 b24 b34",real=True)
bvec=[b12,b13,b14,b23,b24,b34]
def antisym(v):
    M=s.zeros(4)
    for (i,j),vij in zip([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],v):
        M[i,j]=vij; M[j,i]=-vij
    return M
def pf(v):
    b12,b13,b14,b23,b24,b34=v
    return b12*b34-b13*b24+b14*b23
F=antisym([f,0,0,0,0,-f])+xi*antisym(bvec)
v=[f+xi*b12,xi*b13,xi*b14,xi*b23,xi*b24,-f+xi*b34]
det=1+sum(x*x for x in v)+pf(v)**2
assert s.expand((s.eye(4)+F).det()-det)==0
# Hessian at xi=0, where sqrt det = 1+f^2.
hess=s.diff(det,xi,2).subs(xi,0)/(4*(1+f*f))-s.diff(det,xi).subs(xi,0)**2/(8*(1+f*f)**3)
expected=(sum(x*x for x in bvec)-2*f*f*pf(bvec))/(2*(1+f*f))
assert s.factor(hess-expected)==0
assert s.simplify(expected.subs({b12:1,b34:-1,b13:0,b14:0,b23:0,b24:0})-1)==0
assert s.simplify(expected.subs({b12:1,b34:1,b13:0,b14:0,b23:0,b24:0})-(1-f*f)/(1+f*f))==0
assert s.simplify(1/(1+f*f)*s.sqrt(1+f*f)-1/s.sqrt(1+f*f))==0

# Conditional source connection and curvature.
t=s.atan(f)/s.pi
cp=1/(s.pi*(1+f*f)); ct=t/f
a=(ct-cp)/(2*t)
assert s.series(a,f,0,4).removeO().coeff(f,1)==s.Rational(1,3)
assert s.simplify(a-(1/f-1/((1+f*f)*s.atan(f)))/2)==0
T=t*sig[2]; Ax=s.I*a*sig[1]; Ay=-s.I*a*sig[0]
assert (Ax*T-T*Ax-(cp-ct)*sig[0]).applyfunc(s.simplify)==s.zeros(2)
assert (Ay*T-T*Ay-(cp-ct)*sig[1]).applyfunc(s.simplify)==s.zeros(2)
fv=s.Matrix(s.symbols("f1:4",real=True)); es=[s.eye(3)[:,i] for i in range(3)]
def ps(v): return sum((v[i]*sig[i] for i in range(3)),s.zeros(2))
As=[s.I*ps(fv.cross(ei))/3 for ei in es]
for i in range(3):
    for j in range(3):
        Fij=(As[j].diff(fv[i])-As[i].diff(fv[j])+As[i]*As[j]-As[j]*As[i]).subs(dict.fromkeys(fv,0))
        assert Fij==2*s.I*ps(es[i].cross(es[j]))/3
# Smooth commuting linear ambiguity: it cannot remove the transverse matrix component.
bb=s.symbols("beta1:4",real=True)
for i,j,l in [(0,1,2),(1,2,0),(2,0,1)]:
    extra=s.I*(bb[j]*sig[i]-bb[i]*sig[j])
    assert s.simplify(s.trace(sig[l]*extra))==0

# Absolute-source factor diagnostic, conditional family only.
H,gamma=s.symbols("H gamma",real=True)
def dn(n):return -n*(n-1)+H*n+gamma
sol=s.solve([dn(0),dn(1)],[H,gamma]); assert dn(2).subs(sol)==-2
assert s.expand(dn(4)-dn(2))==2*H-10
assert s.expand(dn(3)-dn(2))==H-4
print("Finite angle orbital/spin cancellation, ladder phases, DBI Hessian/LSZ, local connection curvature, and absolute-source obstruction all passed.")
