"""Independent hostile audit, exact complex Lorentz fixtures distinct from candidate.
Run with Python/SymPy. This tests algebra, not physical SFT sewing or a soft limit.
"""
import sympy as S
from itertools import combinations
I=S.I
eta=S.diag(-1,1,1,1)
G0=S.diag(-1,1,1,1,1,1,1,1,1,1)
dots=lambda a,b: (a.T*eta*b)[0]
sim=lambda M:M.applyfunc(S.simplify)
L0=S.Matrix([[1,0],[0,1],[1,0],[0,I]])
assert L0.T*eta*L0==S.zeros(2)
p=S.Matrix([3,0,1,0]); k=S.Matrix([3,1,1,0])
pn=S.Matrix([2,2,0,0,0,0]); kn=S.Matrix([2,1,1,1,0,0])
P=S.Matrix.hstack(p,k); N=S.Matrix.hstack(pn,kn)
assert dots(p,p)+pn.dot(pn)==0
assert dots(k,k)+kn.dot(kn)==0
L=sim(L0*(P.T*eta*L0).inv())
assert sim(P.T*eta*L)==S.eye(2)
assert sim(L.T*eta*L)==S.zeros(2)
l,m=L[:,0],L[:,1]
P10=P.col_join(N)
L10=L.col_join(S.zeros(6,2))
p10,k10=P10[:,0],P10[:,1]
l10,m10=L10[:,0],L10[:,1]
qcross=(p10.T*G0*k10)[0]
assert qcross!=0

# Six-dimensional span of all null-plane Pluecker coordinates proves existence.
e=[S.eye(4)[:,i] for i in range(4)]
pairs=list(combinations(range(4),2))
rows=[]
for i,j,kx in [(1,2,3),(2,3,1),(3,1,2)]:
    for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]:
        u=e[0]+a*e[i]; v=e[j]+b*I*e[kx]
        assert dots(u,u)==dots(v,v)==dots(u,v)==0
        rows.append([u[r]*v[s]-u[s]*v[r] for r,s in pairs])
assert S.Matrix(rows).rank()==6

# Independent geometric pullback checks: nilpotent in mixed product? No.
# Gauge endomorphisms h=p ell*+ell p*. Mixed metric pullback vanishes but
# inverse and determinant variations do not, even with commuting vector fields.
H=sim(p10*l10.T*G0+l10*p10.T*G0)
J=sim(k10*m10.T*G0+m10*k10.T*G0)
assert sim(H*J+J*H-qcross*(l10*m10.T*G0+m10*l10.T*G0))==S.zeros(10)
assert sim(H*J+J*H)!=S.zeros(10)
assert S.simplify(S.trace(H))==S.simplify(S.trace(J))==2 and S.simplify(S.trace(H*J))==0
# tr log(I+sH+tJ) cross = -tr(HJ); sqrt determinant mixed derivative =1.
assert S.simplify(S.trace(H)*S.trace(J)/4-S.trace(H*J)/2)==1

# Physical dilaton endomorphisms X,Y include unit trace direction.
s,t=S.symbols('s t', real=True)
X=S.eye(10)-H; Y=S.eye(10)-J
V=s*X+t*Y
c=1+s+t
# A preserves shared L, B belongs to L, normal projection annihilates L.
A=(S.eye(10)+V)[:4,:4]; B=V[:4,4:]; C=(S.eye(10)+V)[4:,4:]
assert sim(A*L-L*S.diag(c-s,c-t))==S.zeros(4,2)
assert sim(B+L*S.diag(s,t)*N.T)==S.zeros(4,6)
assert sim(C-c*S.eye(6))==S.zeros(6)
AinvB=-L*S.diag(s/(c-s), t/(c-t))*N.T
assert sim(A*AinvB-B)==S.zeros(4,6)
assert sim(B.T*eta*AinvB)==S.zeros(6)
assert S.simplify(A.det(method='domain-ge')-(1+s)**2*(1+t)**2)==0

def tr(M,degree=3):
    return M.applyfunc(lambda z:sum(co*s**i*t**j for (i,j),co in S.Poly(S.expand(z),s,t).terms() if i+j<=degree))
expV=S.eye(10)+V+V**2/2+V**3/6
Aexp=expV[:4,:4]; Bexp=expV[:4,4:]; Cexp=expV[4:,4:]
Wa=Aexp-S.eye(4); Ai=tr(S.eye(4)-Wa+Wa**2-Wa**3)
assert sim(tr(Bexp.T*eta*Ai*Bexp))==S.zeros(6)
assert sim(Cexp-(1+s+t+(s+t)**2/2+(s+t)**3/6)*S.eye(6))==S.zeros(6)
W=V[:4,:4]; A0=S.eye(4)+W+W**2/2+W**3/6
A0inv=S.eye(4)-W+W**2/2-W**3/6
T=sim(tr(A0inv*(Aexp-A0)))
Tst=T.diff(s).diff(t).subs({s:0,t:0})
assert Tst!=S.zeros(4) and sim(Tst*Tst)==S.zeros(4)
assert sim(tr(T*T))==S.zeros(4)
assert sim(tr(T*L))==S.zeros(4,2)
assert sim(tr(T.T*eta*A0-eta*A0*T))==S.zeros(4)
shear=S.eye(4)+T/2
assert sim(tr(shear.T*eta*A0*shear-eta*Aexp))==S.zeros(4)

# Static shear need not be invisible at fixed covariant photon field.
F=S.zeros(4);F[0,1]=F[1,3]=1;F[1,0]=F[3,1]=-1 # simple wedge
def delta_kinetic(F,delta):
    # K=1/4 tr(G^-1 F G^-1 F^T)
    return S.simplify(-S.trace(delta*eta*F*eta*F.T+eta*F*delta*eta*F.T)/4)
# Find exact nonzero independent simple F test, not a null external on-shell claim.
nonzero=[]
for i,j in pairs:
    F=S.zeros(4);F[i,j]=1;F[j,i]=-1
    effect=delta_kinetic(F,Tst)
    if effect!=0: nonzero.append((i,j,effect))
assert nonzero

# Explicit finite Maxwell gauge leg contact.
tau=S.symbols("tau", nonzero=True)
a=S.Matrix([1,0,0,1]); eps=S.Matrix([0,1,0,0])
q=tau*p; d=a+q; cur=S.Matrix([d[3],0,0,d[0]])
xi=l/tau
assert dots(a,a)==dots(a,eps)==dots(d,cur)==dots(eps,cur)==0
v=dots(xi,a)*eps+q*dots(xi,eps)
contact=S.simplify(dots(v,cur)); assert contact!=0 and not contact.has(tau)
h=q*xi.T*eta+xi*q.T*eta # endomorphism
def wedge(a,b):
    a=eta*a;b=eta*b
    return a*b.T-b*a.T
F1=wedge(a,eps);F2=-wedge(d,cur)/dots(d,d)
dginv=-h*eta
raw=S.simplify((S.trace(h)/2*S.trace(eta*F1*eta*F2.T)+S.trace(dginv*F1*eta*F2.T+eta*F1*dginv*F2.T))/2)
assert S.simplify(raw-contact)==0
leg=S.simplify(S.trace(eta*wedge(d,v)*eta*F2.T)/2)
assert S.simplify(leg+raw)==0
# Changing first field can cancel (plane-wave derivative convention); finite
# term is not removable as zero pole residue before combining this Ward pair.

# Coexact RR lift: contraction p into ell^wedge deltaell^wedge p.
# For a general test deltaell satisfying p.deltaell=0, expected deltaell^p.
norm=lambda v:(p10.T*G0*v)[0]
dl=S.eye(10)[:,7]-norm(S.eye(10)[:,7])*l10
assert norm(dl)==0 and norm(l10)==1 and norm(p10)==0
wedge2=lambda u,v: u*v.T-v*u.T
contraction=norm(l10)*wedge2(dl,p10)-norm(dl)*wedge2(l10,p10)+norm(p10)*wedge2(l10,dl)
assert sim(contraction-wedge2(dl,p10))==S.zeros(10)

# Polarization overlap e:e' entirely determined by reference invariants.
ep=S.eye(10)-H; ek=S.eye(10)-J
lm=k10/qcross; mk=p10/qcross
erp=S.eye(10)-p10*lm.T*G0-lm*p10.T*G0
erk=S.eye(10)-k10*mk.T*G0-mk*k10.T*G0
assert S.simplify(S.trace(ep*ek))==6 and S.simplify(S.trace(erp*erk))==8
print("Independent null bivector span, affine and cubic geodesic Schur/shear, determinant, gauge metric cross, and RR pass.")
print("Hard fixed-F effects from nonzero traceless shear:",nonzero)
print("Exact finite Maxwell direct metric contact:",contact, "; reference overlap: 6 versus 8 before normalization")
# An analytic finite-ray test cannot determine the ordered coefficient unless
# the ray limit is taken in the physical order or shown uniform.
g,z=S.symbols("g z", positive=True)
f=g/(g+z*z)  # relative half-order coefficient of sqrt(g)*f
assert S.limit(S.limit(f,g,0,dir="+"),z,0,dir="+")==0
assert S.limit(S.limit(f,z,0,dir="+"),g,0,dir="+")==1
# Agmon 2205.00609v1 Eq 2.64: fixed cutoff soft-first endpoint.
y=S.symbols("y",positive=True)
assert S.limit(y/(1+y)**2,y,1)==S.Rational(1,4)
assert S.limit(y/(1+y)**2,y,0)==0
print("Soft-first/weak-first nonuniform negative control and Agmon endpoint pass.")
