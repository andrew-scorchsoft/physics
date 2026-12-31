"""Exact finite matrix and parity orbit checks. Does not test actual string integration chains."""
import sympy as s
I=s.I
for d,sgn in [(2,1),(4,-1)]:
    # arbitrary invertible integer triangular A, B fixed by P^2.
    A=s.eye(d)
    for i in range(d-1): A[i,i+1]=i+2
    B=sgn*A.inv()
    P=s.BlockMatrix([[s.zeros(d),A],[B,s.zeros(d)]]).as_explicit()
    assert P*P==sgn*s.eye(2*d) and P.det()==1
assert I**8==(-I)**8==1
for ghost in [I,-I]:
    lam=-ghost
    assert ghost/lam==-1 # ghost state paired with inverse broken-fermion state
    assert ghost**2==-1
# Involution on an even paired trace object; minus parity on the marked tensor.
P=s.diag(1,1,-1,-1)
a,b,c,d=s.symbols("a b c d")
T=s.Matrix([[0,0,a,b],[0,0,c,d],[a,c,0,0],[b,d,0,0]])
assert P*T*P.inv()==-T and s.trace(T)==0
# Orbit projection commutes with an equivariant linear boundary operator.
P=s.diag(1,-1,I,-I)
v=s.Matrix(s.symbols("v:4"))
av=lambda v: sum((P**j*v for j in range(4)),s.zeros(4,1))/4
L=s.diag(*s.symbols("l:4"))
assert L*av(v)==av(L*v) and P*av(v)==av(v)
print("PASS parity of mixed measure, two-ghost marked trace and linearized orbit average")
