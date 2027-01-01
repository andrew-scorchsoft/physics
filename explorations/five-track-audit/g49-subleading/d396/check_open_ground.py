"""D396 two-photon mixed NS/R ground projection, exact symbolic checks.

No full physical dressed two-point disk is claimed. The determinant tests
separate a physical leading conformation from off-shell variable changes.
"""
from itertools import product
import sympy as s

# Exterior algebra for the eight undotted theta variables.
def add(*ps):
    out={}
    for p in ps:
        for a,c in p.items(): out[a]=out.get(a,0)+c
    return {a:s.expand(c) for a,c in out.items() if s.expand(c)!=0}
def sc(c,p): return {a:s.expand(c*v) for a,v in p.items() if c*v!=0}
def mul(p,q):
    out={}
    for a,c in p.items():
        for b,d in q.items():
            if a&b:continue
            sign=(-1)**sum((b&((1<<i)-1)).bit_count() for i in range(8) if a&(1<<i))
            out[a|b]=out.get(a|b,0)+sign*c*d
    return {a:s.expand(c) for a,c in out.items() if s.expand(c)!=0}
def mon(i,A):return {1<<int(2*A+i):s.Integer(1)}
def times(ps):
    z={0:s.Integer(1)}
    for p in ps:z=mul(z,p)
    return z
def q(k,A):return add(sc(k[0],mon(0,A)),sc(k[1],mon(1,A)))
def T(k,A):return sc((-1)**A,times(q(k,B) for B in range(4) if B!=A))
def U(k,C):
    return add(*(mul(add(mul(mon(0,C),mon(1,D)),
                      sc(-1,mul(mon(1,C),mon(0,D)))),T(k,D))
                  for D in range(4)))

a,b,c,d=s.symbols("a b c d")
ki,kj=(a,b),(c,d)
theta8=(1<<8)-1
coeff=s.Matrix(4,4,lambda A,C:mul(T(ki,A),U(kj,C)).get(theta8,0))
angle=a*d-b*c
print('odd theta pairing',s.simplify(coeff[0,0]/angle**3))
assert coeff==s.eye(4)*coeff[0,0]
assert s.simplify(coeff[0,0]/angle**3)!=0

# Independent alternating mass (one physical h>0 fixture, scaled).
x,y=s.symbols('x y',nonzero=True)
H=s.Matrix([[0,x,0,0],[-x,0,0,0],[0,0,0,y],[0,0,-y,0]])
assert H.T==-H
assert H.inv()*H==s.eye(4)
chi_pair=sum((H.inv()*H)[A,C]*coeff[A,C] for A,C in product(range(4),repeat=2))
assert s.simplify(chi_pair-4*coeff[0,0])==0
# One dotted spinor from each w endpoint is paired by the inverse alternating
# spin metric (orientation sign can change, not the power or tensor).
u,v,z,t=s.symbols('u v z t')
eps=s.Matrix([[0,1],[-1,0]])
square=(s.Matrix([u,v]).T*eps*s.Matrix([z,t]))[0]
assert square==u*t-v*z
print('un-oriented odd pairing nonzero; tensor degree 4: angle^3 square')
# single null momentum and minimal little-group census:
# ordinary one-photon matrix has no other tangent vector. A repeated same
# spinor cannot contract itself. w endpoint permits one or two dotted indices.
for n_dot in (1,2):
    for top in (False,True):
        l_min=n_dot+(2 if top else -2)
        if l_min>=0:
            print('dotted slots',n_dot,'top',top,'L,R',l_min,n_dot)
assert (3+1+3+1)//2==4
assert (4+2+4+2)//2==6

# Retained NS ground projected one-/two-photon local source. Keep an arbitrary
# pair of nonparallel triplets.
h,e,X,Y=s.symbols('h e X Y')
m,bi,bj,ci=s.symbols('m b_i b_j c_ij')
g=s.symbols('g')
I=s.eye(2); sx=s.Matrix([[0,1],[1,0]]); sz=s.diag(1,-1)
A=sx+sz; B=2*sx-sz
P=s.trace(A*B)/2
K=h*I-X*A-Y*B
# Delta denotes the candidate first subleading coefficient in a formal marker e.
D=m*h*h*I-h*(X*bi*A+Y*bj*B)+X*Y*ci*P*I
# d[-log det K]/de = -Tr(K^-1 D)
delta=-s.trace(K.inv()*D)
xy=s.simplify(s.diff(delta,X,Y).subs({X:0,Y:0}))
assert s.simplify(xy-2*P*(bi+bj-2*m-ci)/h)==0
print('NS single-pole coefficient',xy)

# Actual fibre congruence variation, transported measure: trace of the
# off-diagonal linear map is zero, h-rescale source-independent.
alpha,beta,gamma=s.symbols('alpha beta gamma')
M=alpha*h*I+beta*X*A+gamma*Y*B
D_map=M*K+K*M
assert s.simplify(s.trace(K.inv()*D_map)-2*s.trace(M))==0
subs={m:2*alpha,bi:2*alpha-2*beta,bj:2*alpha-2*gamma,
      ci:-2*(beta+gamma)}
assert s.expand((bi+bj-2*m-ci).subs(subs))==0
print('projected two-photon one-pole coefficient is invariant under fibre map')

# Biased physical mixed NS leg. Both probes are NULL triplets, orthogonal
# to constant bare bias. Unlike a real sigma_x probe each is a photon.
sy=s.Matrix([[0,-s.I],[s.I,0]])
A=sx+s.I*sy
B=sx-s.I*sy
P=s.trace(A*B)/2
assert P==2 and A**2==s.zeros(2) and B**2==s.zeros(2)
assert A[0,0]==B[0,0]==A[1,1]==B[1,1]==0
d0,b0,c0,u0,v0=s.symbols('d0 b0 c0 u0 v0')
def vm(A,D,E):
    return -(1+D*h)*A-E*h*(sz*A-A*sz)
def schur(b,c,u):
    # external W+ kernel vanishes at h=bias; W- kernel has 2h gap.
    V1=vm(A,b,u)
    V2=vm(B,b,u)
    return c*P-(V1[0,1]*V2[1,0]+V2[0,1]*V1[1,0])/(2*h*(1+d0*h))
F_top=schur(bi,ci,u0)
F_bot=schur(b0,c0,v0)
compare=s.simplify(s.limit(F_top-F_bot,h,0))
assert s.expand(compare-P*(ci-c0-2*(bi-b0)))==0
print('on-shell bias: top-top vs bottom-bottom difference',compare)
# Cross-check D395 alternative invariant formula.
a_H,b_odd,eps2=s.symbols('a_H b_odd epsilon_2')
deltaS1=2*a_H+(2*b_odd+6*eps2)/7
I_d395=eps2-b_odd-3*a_H
assert s.simplify(4*(a_H+eps2)-s.Rational(7,2)*deltaS1-I_d395)==0
print('D395 I reconstructed from matched lambda^0 two-photon residue and DeltaS1')
# Bare spectral zero K=(h-J.sigma)(1+z_h h+z_F J.sigma) with common chart:
z_h,z_f=s.symbols('z_h z_F')
assert s.expand((bi+bj-2*m-ci).subs({bi:z_h-z_f,bj:z_h-z_f,m:z_h,ci:-2*z_f}))==0
print('bare spectral zero fixes only the invariant, not individual kernel coefficients')
# Leading GG (4.10) has same source for the two conjugate NS/R orientations.
# Contraction of the boson inverse eps and R inverse H is a symmetric
# tensor on paired odd-source labels. Both odd orderings then cancel.
combined=s.kronecker_product(H.inv(),eps)
assert combined.T==combined
# For explicit exterior-valued sources, compare the two oriented orderings.
def eta3(k,spin,A,alpha):
    return sc(spin[alpha],T(k,A))
def eta5(k,spin,A,alpha):
    return sc(spin[alpha],add(*(sc(H[A,D],U(k,D)) for D in range(4))))
odd3=[eta3(ki,(u,v),A,al) for A in range(4) for al in range(2)]
odd5=[eta5(kj,(z,t),A,al) for A in range(4) for al in range(2)]
def sew(X,Y):
    return add(*(sc(combined[i,j],mul(X[i],Y[j])) for i,j in product(range(8),repeat=2)))
term35=sew(odd3,odd5)
term53=sew(odd5,odd3)
assert term35.get(theta8,0)!=0
assert add(term35,term53)=={}
print('both conjugate odd-source orders cancel in leading GG orientation')
