"""Independent moment, contamination and spin-pole tests for the combined inference."""
import sympy as s
from itertools import combinations_with_replacement
n=s.symbols('n',integer=True,nonnegative=True)
A,B,C,D,E,F=s.symbols('A B C D E F')
p=[A+2*B+F,A+3*B+2*C+2*D+2*E,B+2*C+4*E]
y=A+(n+2)*B+2*n*C+(2*n*D+2*n*(2*n+1)*E+F)/(n+1)
assert s.cancel(y*(n+1)-sum(p[i]*n**i for i in range(3)))==0
L=F-2*D+2*E
assert s.cancel(3*y.subs(n,2)-6*y.subs(n,1)+3*y.subs(n,0)-L)==0
u,v,w=s.symbols('u v w')
assert s.Matrix([[1,0,0],[1,1,1],[1,-1,1]]).det()==2
# Six, seven and eight extra constant scalar spectators. The contact
# contributes per disk in units of m_n, not the raw relative response.
yy=[y.subs(n,i)+(6+i)*u for i in range(3)]
assert s.expand(yy[2]-2*yy[1]+yy[0]-L/3)==0
# A contact at each of the 2,1,0 minimal scalar sources also drops out.
yy=[y.subs(n,i)+(2-i)*v for i in range(3)]
assert s.expand(yy[2]-2*yy[1]+yy[0]-L/3)==0
assert [y.subs(n,i).subs(dict(zip([A,B,C,D,E,F],[0,0,s.Rational(1,2),-1,0,0])))
        for i in range(3)]==[0,0,s.Rational(2,3)]
# All symmetric flavour matrices are detected by the singlet quadratic
# form in two dotted rows of lambda after changing to the H frame.
ind=list(combinations_with_replacement(range(4),2))
def entries(X):
    return [X[i,j] for i,j in ind]
def matrix(u):
    T=s.zeros(4)
    for x,(i,j) in zip(u,ind):
        T[i,j]=T[j,i]=x
    return T
z=s.symbols('z0:10')
H=s.Matrix([[0,1,2,3],[-1,0,4,5],[-2,-4,0,6],[-3,-5,-6,0]])
assert H.det()!=0
R=H.inv()*matrix(z)*H.inv()
assert R==R.T
assert s.Matrix(entries(R)).jacobian(z).rank()==10
assert s.simplify((H.inv()*matrix(z)).trace())==0
print('Three calibrations, two spectator counts, counterexample and odd-background rank pass')
