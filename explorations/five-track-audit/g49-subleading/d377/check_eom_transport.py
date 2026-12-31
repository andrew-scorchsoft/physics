import sympy as s
Q,c=s.symbols("Q c", positive=True)
P=1/Q
deltaP=s.diff(1/(Q+c*Q**2),c).subs(c,0)
assert deltaP==-1
assert s.simplify(deltaP+Q*P/2+Q*P/2)==0
# Both ends occur even at a self sewing; arbitrary distinct stub profiles.
a,b=s.symbols("a b")
assert s.expand(a*b+a*(1-b)+(1-a)*b+(1-a)*(1-b))==1
p=s.symbols("p1:5")
from functools import reduce
assert s.diff(reduce(lambda x,y:x*y,[1+c*z/2 for z in p]),c).subs(c,0)==sum(p)/2
# Verify gauge-covariant F leg shift on a concrete Euclidean four-momentum.
k=s.Matrix([1,2,3,4]); A=s.Matrix(s.symbols("A0:4"))
F=k*A.T-A*k.T
# -partial^2 factor from Fourier derivatives; omit universal i.
dA=(k.dot(k)*A-k*k.dot(A))/2
dF=k*dA.T-dA*k.T
assert s.simplify(dF-k.dot(k)*F/2)==s.zeros(4)
R=s.Symbol("R",positive=True)
long=(1+c*Q)*s.exp(-R*(Q+c*Q**2))/(Q+c*Q**2)
short=(1+c*Q)*(1-s.exp(-R*(Q+c*Q**2)))/(Q+c*Q**2)
assert s.simplify(s.diff(long,c).subs(c,0)+R*Q*s.exp(-R*Q))==0
assert s.simplify(s.diff(long+short,c).subs(c,0))==0
a=s.Symbol("a")
assert s.diff(-a*(a+2)/(2*(1+a)**2),a).subs(a,1)==-s.Rational(1,8)
print("transverse propagator, induced end vertices, gauge-covariant F and stub partitions pass")
