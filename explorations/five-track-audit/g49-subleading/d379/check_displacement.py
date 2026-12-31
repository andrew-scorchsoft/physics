"""D379. Displacement, tilt and current with D375's two exterior implementations."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'d375'))
from check_soft8 import complete, component, polarise, amplitude, seed, hol, bracket, T
from check_soft10 import project, T as T10
from check_direct import one, two

zero=(0,0)
Y=[(0,1)]*2+[(1,2)]*2
out=[pair+(4,) for pair in Y]

def close(chart,u=zero,v=zero):
    L=[u]+chart[0]+[(1,0),(0,1)]
    return L, complete(L,[v]+chart[1])

def row(chart):
    L,D=close(chart)
    assert all(bracket(L,i,j)*bracket(D,i,j) for i,j in combinations(range(1,6),2))
    return project(L,D,out)

L,D=close(one)
X=component(amplitude(L,D,seed()),Y)
assert X==polarise(L,D,Y)==681984
a,b=[polarise(*close(one,v=w),hol) for w in [(1,0),(0,1)]]
J=D[4][0]*a+D[4][1]*b
assert (a,b,J,T)==(172800,881280,-10229760,95232)
assert (Fraction(T,X),Fraction(J,X))==(Fraction(31,222),-15)
print('p8 X, S(e1), S(e2), J, T:',X,a,b,J,T)
print('S(e1)/X, S(e2)/X:',Fraction(a,X),Fraction(b,X))

H=sp.Matrix([row(one),row(two)])
v=sp.Matrix([6,1,8])
assert H.rank()==2 and H*v==sp.Matrix.zeros(2,1)
t=sp.symbols('t')
M,N=close(one,L[4],(t*D[5][0],t*D[5][1]))
assert all(bracket(M,0,j)*bracket(N,0,j)==0 for j in (4,5))
B=sp.Matrix([[sp.expand(p).coeff(t,1) for p in project(M,N,out)]])
C=H.col_join(B)
assert C.det()!=0 and (B*v)[0]==-1698969600 and (T10*v)[0]==22118400
print('p10 leading rows, tilt row:',C,'det',C.det())
print('T/tilt on leading kernel', (T10*v)[0]/(B*v)[0])
print('T in these three rows:',T10*C.inv())

# Independent closed form at a soft scalar on leg 0.
for chart in (one,two):
    l,d=close(chart)
    closed=4*bracket(l,1,4)**2*bracket(d,3,5)**2*sum(
        bracket(d,i,4)**2*bracket(l,i,5)**2 for i in range(1,4))
    assert polarise(l,d,Y)==closed
    print('Scalar from hard minors:',closed)
