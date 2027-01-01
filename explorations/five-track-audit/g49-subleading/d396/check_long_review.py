"""Independent finite-determinant, complex first-order, moving-source and cutoff review."""
import sympy as S
import mpmath as mp

h,s,t=S.symbols('h s t', positive=True)
D=S.diag(h,h,h+2,h+7)
V=S.Matrix([[1+h,2,3,0],[-2,h,4,5],[1,0,2,1],[2,3,0,1]])
W=S.Matrix([[3,0,2,7],[1,h,-1,1],[-3,5,1,0],[0,2,4,3+h]])
U=S.Matrix([[1,2,0,3],[3,0,4,1],[1,2,3,0],[0,3,2,h]])
# direct determinant coefficient by multilinearity in columns, without log-trace formula
def mat(cols):
    return S.Matrix.hstack(*cols)
base=[D[:,i] for i in range(4)]
d0=D.det()
d1=d2=d12=0
for i in range(4):
    c=base.copy(); c[i]=V[:,i]; d1+=mat(c).det()
    c=base.copy(); c[i]=W[:,i]; d2+=mat(c).det()
    c=base.copy(); c[i]=U[:,i]; d12+=mat(c).det()
    for j in range(4):
        if i==j: continue
        c=base.copy(); c[i]=V[:,i]; c[j]=W[:,j]; d12+=mat(c).det()
exact=S.factor(-d12/d0+d1*d2/d0**2)
Ni=S.diag(1/(h+2),1/(h+7))
A=S.trace(V[:2,:2]*W[:2,:2])
B=S.trace(U[:2,:2]-V[:2,2:]*Ni*W[2:,:2]-W[:2,2:]*Ni*V[2:,:2])
heavy=S.trace(Ni*V[2:,2:]*Ni*W[2:,2:]-Ni*U[2:,2:])
assert S.simplify(exact-A/h**2+B/h-heavy)==0
pole=S.series(exact,h,0,1).removeO().expand().coeff(h,-1)
assert S.simplify(pole-(S.diff(A,h)-B).subs(h,0))==0
print('independent determinant mixed pole:',pole)
# Complex first-order Ramond: actual algebraic square, not absolute-value square
r=S.symbols('r',positive=True)
phi=S.symbols('phi',real=True)
g0=S.diag(S.Matrix([[0,2*r],[-2*r,0]]),S.Matrix([[0,2*r],[-2*r,0]]))
g=S.exp(S.I*phi)*g0
H=-g*g/4
assert S.simplify(g.det())==16*r**4*S.exp(4*S.I*phi)
assert S.simplify(H.det())==r**8*S.exp(8*S.I*phi)
assert S.simplify(S.diff(g.det(),phi)/g.det())==4*S.I
assert S.simplify(S.diff(H.det(),phi)/(2*H.det()))==4*S.I
assert S.simplify((g.conjugate().T*g/4).det())==r**8
# nilpotent remainder
eta,J=S.symbols('eta J')
Z=(h-J+eta*J**2)*(h+J+eta*J**2)
corr=-S.diff(Z,eta).subs(eta,0)/Z.subs(eta,0)
assert S.series(corr,J,0,3).removeO().coeff(J,2)==-2/h
# repeated-cut unequal lengths, one-short faces restore all next Laurent coefficient
L=[S.Integer(2),S.Integer(3),S.Integer(7)]
k=len(L)
all_long=S.exp(-h*sum(L))/h**k
one_short=sum((S.exp(-h*(sum(L)-L[i]))*(1-S.exp(-h*L[i]))/h**k for i in range(k)),S.Integer(0))
assert S.series(all_long,h,0,0).removeO().expand().coeff(h,-k+1)==-sum(L)
assert S.series(one_short,h,0,0).removeO().expand().coeff(h,-k+1)==sum(L)
Ltot=sum(L)
total=S.exp(-h*Ltot)*sum((h*Ltot)**j/S.factorial(j) for j in range(k))/h**k
assert S.series(total,h,0,0).removeO().expand()==h**(-k)
# Small real source kernel perturbation does not control mixed derivative coefficient
dH=h**3*S.sin(s/h)*S.sin(t/h**2)
special={s:0,t:0}
assert dH.subs(special)==0
assert S.diff(dH,s).subs(special)==0 and S.diff(dH,t).subs(special)==0
assert S.diff(dH,s,t).subs(special)==1
baseH=h+s+t
def log_st(H):
    return (S.diff(H,s)*S.diff(H,t)/H**2-S.diff(H,s,t)/H).subs(special)
assert S.simplify(log_st(baseH+dH)-log_st(baseH))==-1/h
# independent two-flight heavy spectral integral numeric
mp.mp.dps=40
for hh,a in [(mp.mpf('.14'),mp.mpf('2')), (mp.mpf('.007'),mp.mpf('7'))]:
    val=mp.quad(lambda T:mp.exp(-hh*T)*(-mp.expm1(-a*T))/a,[0,1,1/hh,mp.inf])
    assert abs(val*hh*(hh+a)-1)<mp.mpf('1e-30')
print('complex algebraic square, nilpotent coefficient, unequal cuts, source-jet counterexample: PASS')
