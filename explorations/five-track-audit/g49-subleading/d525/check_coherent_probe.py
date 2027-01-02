"""Exact Clifford/Cayley and same-spinor quartic obstruction, not a physical amplitude."""
import sympy as S
I=S.I; Id=S.eye(2); I4=S.eye(4)
p1=S.Matrix([[0,1],[1,0]]);p2=S.Matrix([[0,-I],[I,0]]);p3=S.diag(1,-1)
kron=S.kronecker_product
G=[kron(p1,Id),kron(p2,Id),kron(p3,p1),kron(p3,p2)]
for a,ga in enumerate(G):
 for b,gb in enumerate(G):assert ga*gb+gb*ga==2*int(a==b)*I4
Gamma4=G[0]*G[1]*G[2]*G[3];P=(I4+Gamma4)/2
# ASD forms (12-34),(13+24),(14-23); use one half of tangent spin generator.
A=[(G[0]*G[1]-G[2]*G[3])/2,(G[0]*G[2]+G[1]*G[3])/2,(G[0]*G[3]-G[1]*G[2])/2]
for a,aa in enumerate(A):
 assert aa*P==aa and aa.conjugate().T==-aa
 for b,bb in enumerate(A):assert aa*bb+bb*aa==-2*int(a==b)*P
B=S.Matrix.hstack(*P.columnspace());assert B.T*B==Id
T=[B.T*a*B for a in A]
f=S.symbols('f1:4');H=sum((x*t for x,t in zip(f,T)),S.zeros(2));r2=sum(x*x for x in f)
assert S.simplify(H*H+r2*Id)==S.zeros(2)
assert S.simplify(H.det()-r2)==0
# Active spin rotation relative to zero flux; doublet convention chosen so v=H u.
U=(Id+H)*(Id-H).inv()
assert S.simplify(U-( (1-r2)*Id+2*H)/(1+r2))==S.zeros(2)
# Conjugate choice of IIB phase yields inverse U, and simply reverses H sign.
assert S.simplify((U+Id).inv()*(U-Id)-H)==S.zeros(2)
# Explicit rotated involution and its unbroken eigenspace; adapt IIB doublet phases.
Gamma=kron(p1,Id)
R=S.diag(U,U.inv())
Jk=S.simplify(R*Gamma)
assert S.simplify(Jk*Jk)==I4
Lft=S.Matrix.vstack(Id+H,Id-H)
assert S.simplify(Jk*Lft-Lft)==S.zeros(4,2)
# Common active spinor constrains all traceless perturbations to one complex null line.
s,t,a,b,c=S.symbols('s t a b c');u=S.Matrix([s,t]);J=S.Matrix([[0,1],[-1,0]])
N=u*u.T*J
assert N*u==S.zeros(2,1) and S.expand(S.trace(N))==0 and S.simplify(N*N)==S.zeros(2)
X=S.Matrix([[a,b],[c,-a]])
L=(X*u).jacobian([a,b,c]);assert L==S.Matrix([[s,t,0],[-t,0,s]])
# Any u != 0 fixes rank2 constraints, even complex u whose bilinear norm vanishes.
mins=[S.expand(L[:,[i,j]].det()) for i,j in ((0,1),(0,2),(1,2))]
assert set(mins)=={t*t,s*s,s*t}
# Direct quartic F:F polarizations via the symmetric lower spinor representation F_i=l_i l_i^T.
def wedge(x,y):return (x.T*J*y)[0]
def polarization(ls):
 return 8*sum(wedge(ls[i],ls[j])**2*wedge(ls[k],ls[l])**2 for i,j,k,l in ((0,1,2,3),(0,2,1,3),(0,3,1,2)))
z=S.symbols('z0:4');ls=[zi*u for zi in z];assert S.expand(polarization(ls))==0
# Non-null constant background plus a common-null-line variation: quartic has degree <=2 in amplitude.
Z=S.Matrix([[a,b],[c,-a]]);p=S.symbols('p');assert S.expand((S.trace((Z+p*N)**2))**2).coeff(p,4)==0
# Four exactly null momenta with conservation, nonzero generic polarization.
v1=S.Matrix([1,0]);v2=S.Matrix([0,1]);ll=[v1,v2,v1+v2,v1-v2]
kk=[-v1-v2,-v1+v2,v1,v2]
qs=[k*l.T for k,l in zip(kk,ll)];assert all(q!=S.zeros(2) and q.det()==0 for q in qs);assert sum(qs,S.zeros(2))==S.zeros(2)
assert polarization(ll)==48
# Joint projector F_i*s=0 has no nonzero common spinor in generic fixture.
Fk=[l*l.T*J for l in ll]
assert S.Matrix.vstack(*Fk).rank()==2
print('PASS exact ASD Clifford, Cayley active block, complex null common-spinor line, nonzero generic momentum-conserving quartic 48')
