"""D369: projected canonical light charged RNS maps and first angle mark.
Not a construction of the quantum BV measure.
"""
import sympy as s
from itertools import product
import mpmath as mp

# SWY SO(6) A.6--A.9: check the minus sign in Hodge dual convention.
chis=s.symbols("chi1:7")
def eta(a,i,j,sgn):
    if i<3 and j<3:return s.LeviCivita(a,i,j)
    if i==3 and j<3:return sgn*int(a==j)
    if j==3 and i<3:return -sgn*int(a==i)
    return 0
Sig=[s.Matrix(4,4,lambda i,j:eta(a,i,j,1)) for a in range(3)]
Sig += [s.I*s.Matrix(4,4,lambda i,j:eta(a,i,j,-1)) for a in range(3)]
Bar=[-x for x in Sig[:3]] + Sig[3:]
H=sum((q*m for q,m in zip(chis,Sig)),s.zeros(4))
Hb=sum((q*m for q,m in zip(chis,Bar)),s.zeros(4))
for a,b in product(range(4),repeat=2):
    dual=sum(s.LeviCivita(a,b,c,d)*H[c,d]/2 for c,d in product(range(4),repeat=2))
    assert s.expand(Hb[a,b]-dual)==0
assert s.expand(H*Hb-sum(q*q for q in chis)*s.eye(4))==s.zeros(4)
print("SWY explicit matrices bar chi = +Hodge in standard index orientation (opposite SWY epsilon); chi bar chi = h I")

eps=lambda i,j:s.LeviCivita(i,j)
# State map q(i,A): R_C -> delta_AC W_i ; W_j -> eps_ij barChi^{AD} R_D.
# Common nonzero picture/charge normalization absorbed into barChi.
def Q(i,A):
    C=s.zeros(2,4);C[i,A]=1
    B=s.Matrix(4,2,lambda D,j:eps(i,j)*Hb[A,D])
    return C,B
for i,j,A,B in product(range(2),range(2),range(4),range(4)):
    ci,bi=Q(i,A);cj,bj=Q(j,B)
    p=eps(i,j)*Hb[A,B]
    assert s.expand(ci*bj+cj*bi-p*s.eye(2))==s.zeros(2)
    defect=bi*cj+bj*ci-p*s.eye(4)
    # Standard LeviCivita orientation: defect rows D, columns C is +eps_ij eps_ABDE chi_EC.
    exact=s.Matrix(4,4,lambda D,C:eps(i,j)*sum(s.LeviCivita(A,B,D,E)*H[E,C] for E in range(4)))
    assert s.expand(defect-exact)==s.zeros(4)
C1,B1=Q(0,0);C2,B2=Q(1,1)
C=C1+C2;B=B1+B2;phi=Hb[0,1]
assert s.expand(C*B-phi*s.eye(2))==s.zeros(2)
R=B*C;assert s.expand(R*R-phi*R)==s.zeros(4)
z=s.symbols("z")
assert s.expand(R.charpoly(z).as_expr()-z**2*(z-phi)**2)==0
print("Q square on W = phi I2; R char poly z^2(z-phi)^2; defect precisely chi equation of motion")

# Polynomial auxiliary extension. Order W2, K2, muP2, muN2.
# Q acts on a column of field components via left matrix, with Qw=muP,
# QmuP=phi w, QmuN=B_N w+K, QK=phi muN-B_N muP. Coefficients Q-closed.
BN=B[2:4,:]
O=s.zeros(2);I=s.eye(2)
blocks=[[O,O,I,O],[O,O,-BN,phi*I],[phi*I,O,O,O],[BN,I,O,O]]
T=s.Matrix.vstack(*(s.Matrix.hstack(*row) for row in blocks))
assert s.expand(T*T-phi*s.eye(8))==s.zeros(8)
print("two auxiliary bosons polynomially close chosen Q2, without phi inverse")

# Exact finite-angle charges. q_ND of mixed R = (J,-J),
# q_NS = q_R + s, q current = +/- s and superghost -1/2.
J=s.symbols("J", real=True)
e=s.Matrix([J,-J]); splus=s.Matrix([s.Rational(1,2),-s.Rational(1,2)])
Wbos=sum((nu*(1-nu)/2 for nu in [s.Rational(1,2)+J,s.Rational(1,2)-J]))
assert s.simplify(Wbos-s.Rational(1,4)+J**2)==0
for sign in (-1,1):
    v=sign*splus; delta=s.simplify(v.dot(e)) # +/- J
    qns=e+v
    assert s.simplify(Wbos+qns.dot(qns)/2-s.Rational(1,2)-delta)==0
    assert s.simplify(Wbos+e.dot(e)/2+s.Rational(3,8)+s.Rational(3,8)-1)==0
    pns=(-v).dot(qns)-s.Rational(1,2)
    pr=v.dot(e)-s.Rational(3,4)-s.Rational(1,4)
    assert s.simplify(pns+1+delta)==0 and s.simplify(pr+1-delta)==0
print("finite-angle mixed NS -> R exponent -1-delta, reverse -1+delta")

# Local radius transport/collar logs for raw branch contour (not full gluing).
d=s.symbols("delta");r1,r2=s.symbols("rho1 rho2",positive=True)
L=lambda r:0 # contour expanded coefficient directly
assert s.expand((s.log(r2)+s.I*s.pi)-(s.log(r1)+s.I*s.pi))==s.log(r2)-s.log(r1)
mp.mp.dps=80
def branch(r,t):
    return r**t*mp.expm1(2j*mp.pi*t)/(2j*mp.pi*t) if t else 1
for r in (mp.mpf('0.23'),mp.mpf("0.71")):
    t=mp.mpf('1e-18')
    slope=(branch(r,t)-branch(r,-t))/(2*t)
    assert abs(slope-(mp.log(r)+1j*mp.pi))<mp.mpf("1e-33")
def prod(r1,r2,t):return branch(r1,-t)*branch(r2,t)
r1=mp.mpf('0.23');r2=mp.mpf('0.71');t=mp.mpf('1e-18')
assert abs((prod(r1,r2,t)-prod(r1,r2,-t))/(2*t)-mp.log(r2/r1))<mp.mpf("1e-33")
assert abs((prod(r1,r1,t)-prod(r1,r1,-t))/(2*t))<mp.mpf("1e-33")
# Gluing parameters, divergent radius issue survives rotation by constant.
R=s.exp(2*s.pi*s.I*d);M=(1-R)/(1+R)
assert s.simplify(s.diff(M,d).subs(d,0)+s.I*s.pi)==0
print("linear raw branch mark log rho + i pi; product residual log(rho2/rho1); M'=-i pi")

# Auxiliary cubic with PCO on arbitrary point y, ghost branch only.
y,h,rr=s.symbols("y h rho",positive=True)
G=(2*y-1)/4
mark=s.diff(rr**(h+d)*G,d).subs(d,0)
assert s.simplify(mark.subs(y,1)-mark.subs(y,0)-rr**h*s.log(rr)/2)==0
print("actual fixed-map auxiliary mixed-pair mark: rho^h log rho times G(y), endpoint change 1/2")
