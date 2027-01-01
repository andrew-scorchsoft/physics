from itertools import permutations
import sympy as s
k=s.symbols('k', real=True)
eta=s.diag(-1,1,1,1)
omega=k*eta
A=eta.inv()*omega
K=512*(-4*s.trace(A**4)+4*s.trace(A**2)**2)
# One normal index, four tangent indices. Contract only the projected electric component.
U=0
for p in permutations(range(4)):
    inv=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
    F=4*k*(-1)**inv
    U+=F**2*s.prod(eta[i,i] for i in p)
U=s.simplify(U/s.factorial(4))
assert K==24576*k**4 and U==-16*k**2
assert s.expand(K-96*U**2)==0
print('Projected F5 and extrinsic-curvature no-force degeneracy PASS (bosonic test only)')
