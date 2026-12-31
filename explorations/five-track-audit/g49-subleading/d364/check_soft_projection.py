import sympy as s
x,delta=s.symbols('x delta', positive=True)
R0,R1=s.symbols('R0 R1')
R=R0+x*R1
E=R*s.exp(x*s.log(delta))/x
C=R*(1-s.exp(x*s.log(delta)))/x
assert s.limit(x*E,x,0)==R0
assert s.limit(E-R0/x,x,0)==R1+R0*s.log(delta)
assert s.limit(C,x,0)==-R0*s.log(delta)
assert s.simplify(E+C-R/x)==0
assert s.limit(E.subs(R0,0),x,0)==R1
assert s.limit(C.subs(R0,0),x,0)==0
print('same sewing pole at every cutoff; finite term log(delta)R0+R1; zero-residue contact R1 survives')
a=s.Matrix([[0,1],[0,0]])
T=a.T
gamma=s.diag(1,-1)
W=s.diag(1,0)
comm=a*T+T*a
assert comm==s.eye(2)
assert s.trace(gamma*comm)==0
assert s.trace(gamma*W*comm)==1
print('weighted contraction need not annihilate internal graded adjoints')
