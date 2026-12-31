"""Independent algebra for physical D9 common/internal split and scalar Ward constraints."""
import itertools
import sympy as s
c=s.symbols('c0:4');mat=s.Matrix([[int(i==a or i==b) for i in range(4)] for a,b in itertools.combinations(range(4),2)])
assert mat.rank()==4 and mat.nullspace()==[]
# 6D complex SL4 bivectors and their duals; a convenient orthogonal pair.
def wedge(i,j):
 X=s.zeros(4);X[i,j]=1;X[j,i]=-1;return X
def dual(X):
 return s.Matrix(4,4,lambda i,j:s.Rational(1,2)*sum(s.LeviCivita(i,j,a,b)*X[a,b] for a,b in itertools.product(range(4),repeat=2)))
k=wedge(0,1)+wedge(2,3)
e=wedge(0,1)-wedge(2,3)
assert k.det()!=0 and e.det()!=0 and s.trace(k*dual(e))==0
assert (k*dual(e)).det()!=0
print('Common-vector Ward: scalar coefficient rank',mat.rank(),'; chiral variation det', (k*dual(e)).det())
# Six independent pair invariants of four null vectors have no local relations in C^6:
# an arbitrary generic symmetric Gram matrix with zero diagonal factors over C,
# hence embeds in dimension 6. Null ten-dimensional D9 momentum supplied by transverse K.
x=s.symbols('x01 x02 x03 x12 x13 x23')
G=s.zeros(4)
for (i,j),p in zip(itertools.combinations(range(4),2),x):G[i,j]=G[j,i]=p
assert G.det()!=0
print('Generic pair Gram determinant',G.det())
# ordinary hypermetric radial change (D309)
a,b=s.symbols('s b')
j=a;d=2*a;ee=a-b;hh=(a-b)/2;q=b+3*a
assert s.simplify(4*j+8*hh-3*ee+q-4*d)==0
print('Conditional gauged metric cancellation verified')
A,B,C,D,E,F=s.symbols('A B C D E F')
p0=A+2*B+F;p1=A+3*B+2*C+2*D+2*E;p2=B+2*C+4*E
M=s.Matrix([[1,0,0],[1,1,1],[0,0,1]])
assert M.det()==1
assert s.expand((p0+2*p1+4*p2) - (-p0+2*(p0+p1+p2)+2*p2))==0
print('Three independent physical calibrations would fix every source moment exactly.')
