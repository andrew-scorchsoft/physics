"""Symbolic coefficient-space comparison for displaced mixed 3pt form factors."""
import sympy as s
L,n=s.symbols("L n")
def quotient(A=0,B=0,C=0,D=0,E=0,F=0):
    return tuple(map(s.expand,(A+2*B+F,A+3*B+2*C+2*D+2*E,B+2*C+4*E)))
original=quotient(D=-6*L,F=-48*L)
rescaled=quotient(A=-12*L,F=-36*L)
rescaled_chi=quotient(A=-12*L,F=-12*L-24*L)
assert original==rescaled==rescaled_chi==(-48*L,-12*L,0)
assert s.expand((-6*L*(2*n+8))-(-12*L*(n+1)-36*L))==0
print("Displaced 3pt quotient and coordinated measure/kinetic rescalings agree:", original)
# Kinetic-aware geometric stub change, normalized r=√a r_old
A,B,C,D,E,F=-16,4,-4,5,1,8
assert quotient(A,B,C,D,E,F)==(0,0,0)
N=s.symbols('N', integer=True, nonnegative=True)
radial=s.expand((N+4)*(N+2)-2*(N+4)*(N+2)+N*N+6*N+8)
assert radial==0
print("Kinetic-aware geometric stub null direction verified for arbitrary source degree")
