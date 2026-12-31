"""Finite mixed strip and its first variation. Algebra, no SFT engine."""
import sympy as s

# A compact two-source test, without imposing commutativity.
h, L, r, H, u, j2, n = s.symbols("h L r H u j2 n", positive=True)
p,q,d=s.symbols("p q d")
A=s.Matrix([[0,1],[0,0]])
B=A.T
T=p*A+q*B
w=s.Matrix([1,2])
M=s.eye(2)-d*T
short=-s.log(M.det())+(1-h*d)*(w.T*T*M.inv()*w)[0]
dw=lambda f:s.diff(f,p,q).subs({p:0,q:0})
contact=dw(short)
assert s.expand(contact-d*d*s.trace(A*B)-(1-h*d)*d*(w.T*(A*B+B*A)*w)[0])==0
assert dw(-s.log(M.det()))!=contact
assert s.limit((contact-d*d*s.trace(A*B)).subs(d,(1-s.exp(-L*h))/h),h,0)==5*L
for alpha in (s.Rational(5,2),s.Integer(4)):
    print("alpha",alpha,"mixed contact",s.N(5*2*s.log(alpha)))
# Noncommuting order, Schur identity and second mark after full restoration.
KL=h*s.eye(2)-(1-h*d)*T*M.inv()
assert (KL*M-h*s.eye(2)+T).applyfunc(s.cancel)==s.zeros(2)
total=-s.log(M.det())-s.log(KL.det()/h**2)
assert s.simplify(dw(total)-s.trace(A*B)/h**2)==0
print("direct / connected split, both orientations and restored Hessian pass")

# Trace-free Pauli triplet. r=z* z, u=z* (j.sigma) z.
def G(f):
    return (r*s.diff(f,r,2)+2*s.diff(f,r)+2*u*s.diff(f,r,u)
            +r*j2*s.diff(f,u,2)-H*(r*s.diff(f,r)+u*s.diff(f,u)))

base=s.exp(-r*r+u)
F=r**4*base
g1=s.expand(G(F)/F)
assert s.expand(g1-(20/r-22*r+4*r**3+(8/r-4*r)*u+r*j2-H*(4-2*r**2+u)))==0
assert s.expand(g1.subs(H,3/r)-(8/r-16*r+4*r**3+(5/r-4*r)*u+r*j2))==0
w0,Z=s.symbols("w0 Z")
for k,f in enumerate([F,G(F),G(G(F))]):
    # With r^-2 dr after passing to Z, bound each monomial separately.
    poly=s.Poly(s.expand((f/base/r**2).subs({H:Z/r,u:w0*r})),r,w0,Z,j2)
    lo=min(power[0] for power in poly.monoms())
    print("G power",k,"worst radial exponent",lo)
    assert lo==2-k
# First variation at any pair count, independent of a vacuum correction.
y=-16+4*(n+2)-8*n+(10*n+2*n*(2*n+1)+8)/(n+1)
assert s.cancel(y)==0
print("all source moments of the first variation vanish")
