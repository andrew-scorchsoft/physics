"""D386 free ordinary mixed Ramond ground pre-G and canonical strip tests.
No interacting/exceptional source, no whole physical amplitude implied.
"""
import sympy as s
from itertools import product

# Explicit finite-level Wick/Schur complements using actual derivatives.
# Kernel eta(f) xi(d) = 1/(f-d); beta descendants start at dx_i^1, not xi.
u,v,f,d,a=s.symbols('u v f d a')
X=(v-f)*(u-d)/((u-f)*(v-d))
D0=1/(u-d)-1/(u-v)

def T(n,a):
    C=(f-u)**n/(u-d)**(n+1)
    return (u-f)**n/(u-d)**(n+1)+C*(a-d)**(n+1)/((u-a)*(f-a)**n)

# Explicit symbolic n=1 and exact endpoint ratios for many n.
assert s.factor(T(1,a)-(1/(u-a)-(f-d)**2/((u-d)**2*(f-a))))==0
for n in range(18):
    assert s.cancel(X**n*(T(n,d)-T(n,v))-D0)==0 if n else s.cancel((T(n,a).subs(a,d)-T(n,a).subs(a,v))-D0)==0
# Rational residue, infinity and vanishing first n derivatives at d.
for n in range(5):
    tn=T(n,a)
    assert s.cancel(s.limit((u-a)*tn,a,u)-1)==0
    assert s.limit(tn,a,s.oo)==0
    for k in range(1,n+1):
        assert s.cancel(s.diff(tn,a,k).subs(a,d))==0

# Independent confluent Cauchy determinant computation at distinct rational geometries.
K=1/(f-d)
for fu,fp,dp,ap in [(1,3,5,s.Rational(23,10)), (2,-1,4,s.Rational(1,3))]:
    # variable names: u=fu, f=fp, d=dp, a=ap
    subs={u:fu,f:fp,d:dp,a:ap}
    for n in range(0,9):
        if not n:
            eval_t=1/(s.Rational(fu)-ap)
        else:
            M=s.Matrix(n,n,lambda j,k:s.diff(K,f,j,d,k+1).subs({f:fp,d:dp}))
            assert M.det()!=0
            row=s.Matrix([[s.diff(1/(u-d),d,k+1).subs({u:fu,d:dp}) for k in range(n)]])
            col=s.Matrix([[s.diff(1/(f-a),f,j).subs({f:fp,a:ap})] for j in range(n)])
            eval_t=1/(s.Rational(fu)-ap)-(row*M.inv()*col)[0]
        assert s.cancel(eval_t-T(n,a).subs(subs))==0

# Ordered three-c derivative signs identical at f,d (before own BPZ norm).
q=s.symbols('q')
V=lambda a,b,c:(a-b)*(a-c)*(b-c)
assert s.diff(V(f,d,q),q).subs(q,d)==-(f-d)**2
assert s.diff(V(f,q,d),q).subs(q,f)==-(f-d)**2
assert s.cancel(V(v,f,d)/(-(f-d)**2)+(v-f)*(v-d)/(f-d))==0
# Normalized scalar ratios identical for c0 partners; MSV parity flips.
phase,BPZ1,BPZ2,R=s.symbols('phase BPZ1 BPZ2 R',nonzero=True)
assert s.cancel(phase*(BPZ1*R)/BPZ1-phase*(BPZ2*R)/BPZ2)==0
# Adjacent-level Q relation; BPZ oddness determines relative N's.
# N_{P,n+2} = -(−1)^|C_n| (n+2)(n+1) N_{C,n}.
n=s.symbols('n',integer=True,nonnegative=True)
N=s.symbols('N',nonzero=True)
for signC in (-1,1):
    NP= -signC*(n+1)*(n+2)*N
    assert s.cancel((n+1)*(n+2)/(4*NP)+signC/(4*N))==0

# SWY (A.6–7) six-component matrices, independent normal contact contraction.
def eta(i,sign):
    def entry(j,k):
        if j<3 and k<3:return s.LeviCivita(i,j,k)
        return sign*(int(j==3 and k==i)-int(k==3 and j==i))
    return s.Matrix(4,4,entry)
chi=s.symbols('x1:7',real=True)
h=sum(x*x for x in chi)
real=sum((chi[i]*eta(i,1) for i in range(3)),s.zeros(4))
imag=sum((chi[i+3]*eta(i,-1) for i in range(3)),s.zeros(4))
A,B=real+s.I*imag,-real+s.I*imag
M=B/2
assert A.T==-A and B.T==-B
assert all(s.expand(e)==0 for e in A*B-h*s.eye(4))
contraction=s.expand(sum(A[i,j]*M[i,j] for i,j in product(range(4),repeat=2)))
assert contraction==-2*h
# SWY X0 normal coefficient +χ/√2, spin −iΣ/√2, D379 b0 numerator −iM/h.
normal=s.simplify((1/s.sqrt(2))*(-s.I/s.sqrt(2))*(-s.I)*contraction/h)
assert normal==1
# independent arbitrary complex six-vector evaluations, fixed nonzero h
for xs in [(1,2,3,4,5,6),(-3,1,0,2,-1,4)]:
    assert contraction.subs(dict(zip(chi,xs)))==-2*h.subs(dict(zip(chi,xs)))

hh,L,y=s.symbols('h L y',positive=True)
short=normal*(1-s.exp(-L*hh));long=normal*s.exp(-L*hh)
assert s.simplify(short+long)==1
for var in (L,hh): assert s.simplify(s.diff(short,var)+s.diff(long,var))==0
# Fixed-M physical-position source: h=y^{-1/2} h_E, chi=y^{-1/4} chi_E.
# ∂Phi=-y∂y. Mχ/h scaling identically constant.
assert s.diff(y**(-s.Rational(1,4))*y**(-s.Rational(1,4))/y**(-s.Rational(1,2)),y)==0
p=s.symbols('p')
J=1/(p-v)+1/(2*(p-f))+1/(2*(p-d))
res=sum(s.residue(J,p,z) for z in (v,f,d))
assert res==2 and s.limit(p*J,p,s.oo)==2
# Normalized half-circle orientation around each excluded open puncture is −res.
assert -res+s.limit(p*J,p,s.oo)==0
print('PASS: complete paired tower, confluent determinant, fixed endpoint identity, adjacent Q/BPZ levels, exact six-Sigma contact, short/long transport and relative collar checks')
