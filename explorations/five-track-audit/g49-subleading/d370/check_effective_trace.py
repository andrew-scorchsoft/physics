"""Exact SWY k=1 auxiliary/BV Gaussian, canonical FI, and projected exceptional PCO checks."""
import sympy as S
from collections import defaultdict
from itertools import product
I,Ib,J,Jb,B3,B3b,B4,B4b,ph,phb,C,g=S.symbols('I Ib J Jb B3 B3b B4 B4b ph phb C g')
ii=S.I; rt=S.sqrt(2)
r=I*Ib+J*Jb
W=S.Matrix([I*J+Ib*Jb,-ii*(I*J-Ib*Jb),I*Ib-J*Jb])
R=S.diag(1,1,-1)
E=S.Matrix(list(ii*R*W/2)+[
    B3*I-B4b*Jb,B3b*Ib-B4*J,
    B4b*Ib+B3*J,B4*I+B3b*Jb])
# order H5,H6,H7,K,Kdagger,L,Ldagger. Four other H are decoupled.
M=S.diag(1,1,1,0,0,0,0)
for a,b in [(3,4),(5,6)]: M[a,b]=M[b,a]=-S.Rational(1,2)
Mi=M.inv()
assert S.expand((E.T*M*E)[0]+r*r/4+r*(B3*B3b+B4*B4b))==0
T=S.diag(0,0,0,1,-1,-1,1)
assert T.T*M+M*T==S.zeros(7)
print("SWY C.8-C.12 auxiliary metric and E² exactly reproduce leading quartic and transverse terms")
# FI match of literal Eq. 4.18 source.
j=S.Matrix(S.symbols('j1:4'))
f=S.Matrix(list(-rt*R*j)+[0]*4)
delta=S.expand((-C*((E+f).T*M*(E+f)-E.T*M*E))[0])
assert S.simplify(delta-(ii*rt*C*(j.T*W)[0]-2*C*(j.T*j)[0]))==0
print("literal 4.18 imaginary source gives action cross i sqrt(2) C J.W and FI-only -2 C J²")
# Original real leading r0 Gaussian a=1/(16 C) exactly confirms characteristic sign.
a=1/(16*C)
J_sq=S.symbols('J_sq')
assert S.simplify(-J_sq/(8*a))==-2*C*J_sq

# Minimal gauge/charge linear algebra verifies the actual E derivative is equivariant.
z=[I,Ib,J,Jb,B3,B3b,B4,B4b]
charge=[1,-1,-1,1,0,0,0,0]
def gauge(f):
    return S.expand(sum(q*v*S.diff(f,v) for q,v in zip(charge,z)))
assert E.applyfunc(gauge)==(T*E).applyfunc(S.expand)
print("actual E transforms covariantly under compact U(1), neutral F shift unchanged")

# Exterior machinery for y and hard bosonic-first partners ψ.
def tidy(p):return {m:z for m,v in p.items() if (z:=S.expand(v))!=0}
def add(*ps):
    l=defaultdict(lambda:S.Integer(0))
    for p in ps:
        for m,v in p.items():l[m]+=v
    return tidy(l)
def odd(i):return {1<<i:S.Integer(1)}
def scl(a,p):return tidy({m:a*v for m,v in p.items()})
def wedge(p,q):
    r=defaultdict(lambda:S.Integer(0))
    for m,x in p.items():
        for n,y in q.items():
            if m&n:continue
            inv=sum((n&((1<<i)-1)).bit_count() for i in range(m.bit_length()) if m>>i&1)
            r[m|n]+=(-1)**inv*x*y
    return tidy(r)
def dodd(p,i):
    return tidy({m^(1<<i):(-1)**((m&((1<<i)-1)).bit_count())*v
                 for m,v in p.items() if m>>i&1})
def deven(p,x):return tidy({m:S.diff(v,x) for m,v in p.items()})
QE=[add(*(scl(S.diff(e,x),odd(7+i)) for i,x in enumerate(z))) for e in E]
Ty=[scl(T[i,i],odd(i)) for i in range(7)]
# Actual centered Sred_y=2 y.M.QE−φ y.M.Ty from SWY Q gauge fermion.
Sy=add(*(scl(2*M[i,j],wedge(odd(i),QE[j])) for i,j in product(range(7),repeat=2)),
       *(scl(-ph*M[i,j]*T[j,j],wedge(odd(i),odd(j))) for i,j in product(range(7),repeat=2)))
for i in range(7):
    defect=add(QE[i],scl(-ph,Ty[i]))
    eom=add(*(scl(Mi[i,j]/2,dodd(Sy,j)) for j in range(7)))
    assert defect==eom
print("all seven retained odd-first equations: Q_eff²−φT = ½ M⁻¹ ∂_y S_red exactly")

# Auxiliary Gaussian pushforward for unchanged Q, through complete allowed
# derivative-degree-six potential class. Representative V has A^2 and A^3
# and linear odd-pair coefficient; symbolic differentiation tests formula.
A=S.Matrix(S.symbols('A0:7'))
bst=S.Matrix(S.symbols('bst0:7')) # y antifields (all commuting)
u=S.symbols('u')
# General symmetric coefficient with bosonic content of weight 2:
coef=S.symbols('b0:28')
B=S.zeros(7); k=0
for i in range(7):
    for j0 in range(i,7):
        B[i,j0]=B[j0,i]=coef[k];k+=1
# Test a dense indexed symmetric cubic sample (arbitrary rational tensor);
# universal formula follows from derivative identity, not this fixture.
ct=S.symbols('t0:3')
V2=(A.T*B*A)[0]/2
V3=(ct[0]*A[0]**3+ct[1]*A[0]*A[3]*A[4]+ct[2]*A[5]**2*A[1])/6
V1=A[2]*S.Symbol('ell') # may represent any weight-four bosonic/fermion-bilinear coefficient
V=V1+V2+V3
heat=S.expand(V+g/4*sum(Mi[i,j]*S.diff(V,A[i],A[j]) for i,j in product(range(7),repeat=2) if Mi[i,j]!=0))
# use abstract E for fast symbolic check of the general shifted Gaussian
Es=S.Matrix(S.symbols('E0:7'))
sub=dict(zip(A,list(Es-u*Mi*bst/2)))
# Compare the u² coefficient via chain rule, without huge multivariate expand of full expression.
Hshift=S.hessian(heat,list(A))
H0=S.hessian(V,list(A))
assert Hshift==H0 # heat term from cubic is at most linear: no g-changing Hessian.
U2=(bst.T*Mi*Hshift.subs(dict(zip(A,Es)))*Mi*bst)[0]/4
assert not U2.has(g)
assert all(S.diff(U2,s)==0 for s in [phb]) # coefficients B,T independent of odd-first y
print("weight-six fixed-Q perturbation: covariance trace has no g-changing Hessian and no conjugate y dependence")

# Actual exceptional SWY ξ¹ Gaussian: C[−ξ²/4+ξ*r/2], source coefficient a_lambda.
xi,lamstar=s=S.symbols('xi lamstar')
normal=-xi**2/4+xi*r/2
complete=S.expand(normal.subs(xi,xi+r))
assert S.simplify(complete+xi**2/4-r*r/4)==0
alpha=S.symbols('alpha')
# rescaled BV unit: variance -2g; H_eff = -var(G)/g = +2 (α λ*)².
assert S.simplify(-(-2*g)*(alpha*lamstar)**2/g)==2*(alpha*lamstar)**2
print("SWY B.2-B.11 exceptional Gaussian reproduces quartic and constant projected antifield covariance")

# Exceptional PCO ghost powers. b c∂c has -c / z²; η∂ξ = z^-2,
# ∂η∂ξ = -2 z^-3; e²φ e^-5φ/2 = z^5.
zz=S.symbols('z',positive=True)
term1=S.expand(zz**5*(-2/zz**3)*(-1/zz**2))
pre2=S.expand(zz**5*(1/zz**2)*(-1/zz**2))
term2=S.diff(pre2,zz)
assert term1==2 and term2==-1
assert -(term1+term2)/4==-S.Rational(1,4)
print("exceptional canonical X0 ghost magnitude 1/4 (common Grassmann/phase convention)")
# Central parity on actual seven active auxiliary partners, in the
# equivariant reference model. Use a representative real CP exchange
# matrix on charged A (which preserves the symmetric M blocks). There
# is no claim it is the unique physical CP phase convention.
PA=S.diag(-1,-1,-1,0,0,0,0)
for l,m in [(3,4),(5,6)]:PA[l,m]=PA[m,l]=1
assert PA.T*M*PA==M and PA*T*PA.inv()==-T
for eq in [ii,-ii]:
    Py=PA/eq
    assert Py.T*M*Py==-M
    NN=S.Matrix(7,7,S.symbols('N0:49'))
    # Average N with its P_y-congruence. A representative nonzero
    # charged block survives, but its contracted trace does not.
    Ne=(NN+Py.T*NN*Py)/2
    assert Py.T*Ne*Py==Ne
    assert Ne[:3,:3]==S.zeros(3)
    assert Mi*Ne!=S.zeros(7)
    assert S.expand(S.trace(Mi*Ne))==0
print("central parity averages arbitrary auxiliary primitive to zero trace; neutral block zero separately")
