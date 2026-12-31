"""D367: what is left once the protected rows are used and closed legs may carry their own correction c."""
import sympy as sp
p0,p1,p2,c,a,q,A,B,C,D,E,k=sp.symbols('p0 p1 p2 c a q A B C D E k')
y=lambda n:(p0+n*p1+n**2*p2)/(n+1)
# R^2 has two closed legs, D^2RF^2 one, D^4F^4 none (photon-leg corrections are the C-type terms already inside p1,p2)
s=sp.solve([y(0)+2*c, y(1)+c],[p0,p1],dict=True)[0]
assert sp.simplify(y(2).subs(s)-(p0-p1+p2).subs(s)/3)==0
print('PASS c_half/m2 = (p0-p1+p2)/3 for every c')
# the referee's warning case: p2=0 and nothing else gives -2c/3
assert sp.simplify(y(2).subs(s).subs(p2,0)+2*c/3)==0
# supersymmetric disk removed by a change of variables: density a*w̄w + q*chi^2, rows a + q/(n+1), plus the p2 term
r={p0:a+q,p1:a}; assert all(sp.simplify(y(n).subs(p2,0).subs(r)-(a+q/(n+1)))==0 for n in range(4))
assert sp.simplify(((p0-p1+p2)/3).subs(r)-(q+p2)/3)==0
print('PASS c_half/m2 = (q+p2)/3; the w̄w number a and the leg number c drop out')
# D370 INVARIANT-RESPONSE (4), written independently: same second difference
Y=lambda n:(A+3*E)+(3*B+3*C*n+12*D)/(n+1)
assert sp.simplify(Y(0)-2*Y(1)+Y(2)-(B-C+4*D))==0
assert sp.simplify(y(0)-2*y(1)+y(2)-(p0-p1+p2)/3)==0
print('PASS same second difference y0-2y1+y2 as D370')
print('m2 =',16/(5*sp.sqrt(sp.pi)))
