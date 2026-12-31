"""Exact graded BV countertests for a strict parent vs reduced Cartan complex."""
import sympy as S
from collections import defaultdict

# odd variable order: psi1, psi2, xstar1, xstar2, phistar, ordinary gauge ghost c.
# x,p=psi* and phi, cstar are even.
x1,x2,p1,p2,y,g,phi,cstar=S.symbols('x1 x2 p1 p2 y g phi cstar')
x=[x1,x2]; p=[p1,p2]
def one(z):return {0:S.sympify(z)}
def odd(i):return {1<<i:S.Integer(1)}
def tidy(r):return {m:q for m,v in r.items() if (q:=S.expand(v))!=0}
def add(*ps):
    r=defaultdict(lambda:S.Integer(0))
    for P in ps:
        for m,a in P.items():r[m]+=a
    return tidy(r)
def scl(a,P):return tidy({m:a*b for m,b in P.items()})
def mul(P,Q):
    r=defaultdict(lambda:S.Integer(0))
    for a,u in P.items():
        for b,v in Q.items():
            if a&b:continue
            inv=sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
            r[a|b]+=(-1)**inv*u*v
    return tidy(r)
def dodd(P,i):
    return tidy({m^(1<<i):(-1)**((m&((1<<i)-1)).bit_count())*v
                 for m,v in P.items() if m>>i&1})
def deven(P,sym):return tidy({m:S.diff(v,sym) for m,v in P.items()})
def Delta(P):
    out={}
    for i in range(2):
        out=add(out,deven(dodd(P,2+i),x[i]),scl(-1,dodd(deven(P,p[i]),i)))
    out=add(out,deven(dodd(P,4),phi),scl(-1,dodd(deven(P,cstar),5)))
    return out
def gauss(P):
    def avg(v):
        q=S.Poly(v,y);r=0
        for (n,),c in q.terms():
            if n%2==0:r+=c*S.factorial2(n-1)*g**(n//2) if n else c
        return S.expand(r)
    return tidy({k:avg(v) for k,v in P.items()})

# Strict full Q on (x,psi), with y inert and integrated on y*=0.
A=S.Matrix([[1,y],[y,y*y]])
B=A.adjugate()
assert A*B==B*A==S.zeros(2)
G=add(*(mul(odd(2+i),scl(A[i,j],odd(j))) for i in range(2) for j in range(2)),
      *(one(-p[i]*B[i,j]*x[j]) for i in range(2) for j in range(2)))
assert Delta(G)=={} and Delta(mul(G,G))=={}
Ge=gauss(G)
Aa=A.applyfunc(lambda z:gauss(one(z)).get(0,0))
Ba=B.applyfunc(lambda z:gauss(one(z)).get(0,0))
assert Aa*Ba==Ba*Aa==g*S.eye(2)
# S_eff coefficient ξ²/2 from log of Gaussian average.
H=scl(-1/g,add(gauss(mul(G,G)),scl(-1,mul(Ge,Ge))))
assert Delta(Ge)=={}
assert Delta(mul(Ge,Ge))!= {}
assert scl(g,Delta(H))==Delta(mul(Ge,Ge))
print("strict full Q²=0; projected Q²_eff=g I, repaired exactly by g ΔH")
# H_0 is not zero even if original H=0.
H0=tidy({k:S.cancel(v).subs(g,0) for k,v in H.items()})
assert H0
print("tree induced H0 nonzero:",H0)

# Cartan test: gauge-neutral phi*, but field-dependent gauge closure is not
# nilpotent on full gauge-invariant cotangent algebra.
# One charged x, psi and phi; use indices 0 and 2 only.
Gc=add(mul(odd(2),odd(0)),one(-p1*phi*x1))
M=scl(-1,add(scl(x1,odd(2)),scl(p1,odd(0))))
assert Delta(Gc)=={} and scl(S.Rational(1,2),Delta(mul(Gc,Gc)))==scl(phi,M)
# For an even G, the Hamiltonian Q acts on elementary coordinates as
# Qx=+∂_x* G, Qpsi=−∂_psi* G, Qphi*=∂_phi G,
# Qpsi*=−∂_psi^L G.  Explicitly Q²φ*=Q(−psi* x)=M.
QphiStar=deven(Gc,phi)
assert QphiStar==one(-p1*x1)
Qx=dodd(Gc,2);Qp=scl(-1,dodd(Gc,0))
assert add(scl(-x1,Qp),scl(-p1,Qx))==M
print("Cartan cotangent Q²φ*=M_gauge ≠0, despite φ* gauge-neutral")
# Strict Weil extension on fields: s x=psi+c x; s psi=phi x+c psi;
# s c=−phi; s phi=0. Verify the closure independently on polynomials.
QxW=add(odd(0),scl(x1,odd(5)))
QpsiW=add(one(phi*x1),mul(odd(5),odd(0)))
QcW=one(-phi)
def sW(P):
    # derivation with coefficients on the left and left derivatives
    return add(mul(QxW,deven(P,x1)),mul(QpsiW,dodd(P,0)),mul(QcW,dodd(P,5)))
assert sW(QxW)==sW(QpsiW)==sW(QcW)=={}
assert sW(scl(-1,odd(5)))==one(phi)
print("Weil fields close, but φ=s(−c) in full unrestricted complex")
# GG rank test for ξ: minors ε_dot ξ_A ξ_B. Rank-two has nonzero simple bivector;
# a rank-one single charge cannot detect a constant shift by closure on χ alone.
for E,expected in [(S.Matrix([[1,0,0,0],[0,1,0,0]]),True),
                   (S.Matrix([[1,2,3,4],[2,4,6,8]]),False)]:
    minors=[E[:,[a,b]].det() for a in range(4) for b in range(a+1,4)]
    assert any(minors)==expected
print("rank-two vs rank-one ghost closure detector verified")
