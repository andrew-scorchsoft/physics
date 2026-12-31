"""D381. Independent real k=2 check of the separated pure block. SymPy only.

The IKKT SU(2) value is known; see Krauth, Nicolai and Staudacher,
hep-th/9803117 (19),(23). Use Sen 2104.15110 (2),(14),(15),
and the h,lambda block signs of D371 check_real_frame.py in exp(-S).
"""
from itertools import product
import sympy as s

I, pi, kr, Q = s.I, s.pi, s.kronecker_product, s.Rational
p = [s.Matrix([[0,1],[1,0]]), s.Matrix([[0,-I],[I,0]]), s.diag(1,-1)]
e = I*p[1]
S = [kr(e,s.eye(2)), kr(p[2],e), kr(p[0],e),
     I*kr(e,p[0]), I*kr(s.eye(2),e), I*kr(e,p[2])]
G = [kr(s.BlockMatrix([[s.zeros(2),t],[t.T,s.zeros(2)]]).as_explicit(), s.eye(4))
     for t in [I*j for j in p]+[s.eye(2)]]
G += [s.diag(kr(e,j),-kr(e,j.conjugate())) for j in S]
assert all(g.T==g for g in G)
for i,j in product(range(10),repeat=2):
    assert G[i]*G[j].H+G[j]*G[i].H == 2*(i==j)*s.eye(16)
# Congruence to the real spatial frame and Euclidean gamma^4=iI.
U = kr((1+I)/2*s.Matrix([[1,I],[1,-I]]),s.eye(8))
assert U.det()==1 and s.expand(U.H*U)==s.eye(16)
rot = [s.expand(U.T*g*U) for g in G]
assert rot[3]==I*s.eye(16)
assert all(g==g.conjugate() for g in rot[:3]+rot[4:])

def pfaffian(A):
    """Top coefficient of exp(y^T A y/2) in the given order."""
    p = 1
    while A.rows:
        j = next(j for j in range(1,A.rows) if A[0,j]!=0)
        if j!=1:
            A.col_swap(1,j)
            A.row_swap(1,j)
            p = -p
        z = A[0,1]
        p *= z
        u,v = A[0:1,2:], A[1:2,2:]
        A = A[2:,2:] + (v.T*u-u.T*v)/z
    return s.simplify(p)

# X is 10 by 3, with columns labelled by T_a=Pauli_a/sqrt(2).
# Rotate its mutually orthogonal columns after SVD into three directions.
# Each of the 3 unordered colour pairs must occur eight times in a matching,
# so the answer for general X is the following constant times det(X^T X)^4.
for dirs in [(0,1,2),(0,4,6),(3,7,9)]:
    A = s.Matrix(48,48,lambda a,b:I*sum(
        s.LeviCivita(a//16,c,b//16)*G[dirs[c]][a%16,b%16] for c in range(3)))
    assert A.T==-A
    assert pfaffian(A)==2**8

# Gram matrix D=X^T X. Verify H=adj(D) has det H=det(D)^2,
# Jacobian -2 det(D)^2 on Sym_3, and Tr H=e_2(D).
a,b,c,d,f,g = v = s.symbols("a b c d f g")
D = s.Matrix([[a,d,f],[d,b,g],[f,g,c]])
H = D.adjugate()
F = s.Matrix([H[0,0],H[1,1],H[2,2],H[0,1],H[0,2],H[1,2]])
assert s.expand(F.jacobian(v).det(method="berkowitz")+2*D.det()**2)==0
assert s.expand(H.det()-D.det()**2)==0
assert s.expand(2*H.trace()-D.trace()**2+(D**2).trace())==0

def gamma3(t):
    return pi**Q(3,2)*s.prod(s.gamma(t-Q(i,2)) for i in range(3))

# Wishart weight det D^3 times det D^4 from the Pfaffian.
# After the change of variable this becomes det H^(5/2)/2.
sen = 2**8*pi**15/gamma3(5)/2*2**Q(27,2)*gamma3(Q(9,2))
V2 = 2*s.sqrt(2)*pi**2
pure = sen / 4**3
L2 = 2**9*pi**Q(27,2)*V2
assert s.simplify(pure/L2)==Q(5,4)
assert s.simplify(sen/(2*pi)**15 - s.sqrt(8*pi)*Q(5,4))==0
assert s.simplify((pure/L2)*2/Q(3,2))==Q(5,3)
print("Unit-determinant spin congruence, Pf=+256, real k=2 pure ratio 5/4, marked ratio 5/3.")
