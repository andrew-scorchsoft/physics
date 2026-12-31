#!/usr/bin/env python3
"""Finite algebra test for the closed Ward commuting-projector hypothesis."""
import sympy as s
# Q=fermionic lowering, B=raising, {Q,B}=I. Use two copies, with one zero-momentum
# block supporting both conserved bra and ket and one nonzero-momentum block.
Q=s.diag(s.zeros(1),s.Matrix([[0,1],[0,0]]))
B=s.diag(s.zeros(1),s.Matrix([[0,0],[1,0]]))
P=Q*B+B*Q
v=s.Matrix([1,1,0]);u=s.Matrix([[1,0,1]])
assert Q*v==s.zeros(3,1) and u*Q==s.zeros(1,3)
a,b=s.symbols('a b');K=s.diag(a,b,b)
assert K*Q==Q*K
assert (u*K*P*v)[0]==0
K_bad=s.Matrix([[a,0,0],[0,b,0],[0,1,b]])
assert (u*K_bad*P*v)[0]==1
assert u*K_bad*(Q*B+B*Q)*v==u*(K_bad*Q-Q*K_bad)*B*v
# Apply one more translation, which commutes with Q, B and the block projection.
assert u*K*P*P*v==s.zeros(1,1)
print('Physical-current Ward algebra and noncommuting-kernel residual pass.')
