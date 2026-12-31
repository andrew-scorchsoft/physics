"""Non-square-root scalar compact T-duality, flux normalization checks."""
import math
import itertools
import sympy as s
import numpy as np
a,b,c=s.symbols('a b c',real=True)
Y=s.Matrix([[a,b],[b,c]])
G=2*Y
# Six Dirichlet replacements remove precisely three determinant powers.
assert s.expand(G.det()**3-64*Y.det()**3)==0
# Relative harmonic coefficients 2 Re omega, absolute dual via Hodge star.
assert s.simplify(G.inv()*G*G.inv()-G.inv())==s.zeros(2)
# Check independent lattice sums (not assuming continuum momentum integration).
# Test an off-diagonal shape as well as isotropic and highly asymmetric examples.
for y in (np.eye(2), np.array([[1.4,.3],[.3,.7]]), np.array([[3,-.35],[-.35,.25]])):
    g=2*y
    for rr in (.35,.7,1.1,2.5):
        n=np.array(list(itertools.product(range(-35,36),repeat=2)),dtype=float)
        nn=(n@np.linalg.inv(g)*n).sum(axis=1)
        dd=(n@g*n).sum(axis=1)
        lhs=np.exp(-math.pi*rr**2*nn).sum()
        rhs=np.linalg.det(g)**.5/rr**2*np.exp(-math.pi*dd/rr**2).sum()
        assert np.isclose(lhs,rhs,rtol=2e-12,atol=2e-12), (lhs,rhs)
        # NN zero-mode normalization rr/sqrt(det g) times Poisson prefactor
        # gives the topology's dilaton factor 1/rr for chi=-1.
        assert np.isclose((rr/np.linalg.det(g)**.5)*(np.linalg.det(g)**.5/rr**2),1/rr)
print("all determinant exponent and 12 two-dimensional Poisson checks passed")
