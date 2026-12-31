"""Single-/double-loop index-p sublattice counting and actual Gaussian kernel."""
from itertools import product
import math
import numpy as np

def rank_mod(a,b,p):
    if not any(x%p for x in a+b): return 0
    return 2 if (a[0]*b[1]-a[1]*b[0])%p else 1
def cardinality_containing(a,b,p):
    # all lines: vertical and one line for every slope
    lines=[{(0,k) for k in range(p)}]+[{(k,k*r%p) for k in range(p)} for r in range(p)]
    return sum(a in L and b in L for L in lines)

for p in (2,3,5,7):
    hist=[0]*3
    for a,b in product(list(product(range(p),repeat=2)),repeat=2):
        r=rank_mod(a,b,p);hist[r]+=1
        assert cardinality_containing(a,b,p)==(p+1,1,0)[r]
    assert hist[2]==(p*p-1)*(p*p-p)
    print("p",p,"rank 0/1/2 counts",hist)

# S=4π U/v in the actual D360 exponent. v,w are unit-area
# 2-dimensional KK vectors; use all signed coordinate integer pairs.
def theta(tau,S,p,N=13):
    coords=np.array(list(product(range(-N,N+1),repeat=2)),dtype=np.int64)
    v=(coords[:,0]+tau*coords[:,1])/math.sqrt(tau.imag)
    norm=np.abs(v)**2
    exponent=S[0,0]*norm[:,None]+S[1,1]*norm[None,:]+2*S[0,1]*np.real(v[:,None]*v.conj()[None,:])
    z=np.exp(-math.pi*exponent)
    det=coords[:,0,None]*coords[None,:,1]-coords[:,1,None]*coords[None,:,0]
    rank2=z[det%p!=0].sum()
    return z.sum(),rank2

# U from u=c=d>0 unequal choices, scaled to dimensionless S.
S=np.array([[0.83,0.31],[0.31,0.74]])
for p in (2,3,5):
    for tau in (1j,0.23+1.21j,0.4+2.3j):
        tot=sum(theta(t,S,p,N=20)[0] for t in [p*tau]+[(tau+b)/p for b in range(p)])
        base,rank2=theta(tau,S/p,p,N=20)
        other=theta(tau,p*S,p,N=20)[0]
        assert rank2>0
        assert abs(tot-(base+p*other-rank2))<2e-11
        print("p=",p,"tau=",tau,"rank2 defect",rank2)

# Exact scaling in the integrated D362 p10 representative.
import sympy as sy
u,c,d,p=sy.symbols('u c d p',positive=True)
g=c*d/(c+d);R=u+g
U=sy.Matrix([[u+d,d],[d,c+d]])
W=u/(U.det()**2*R)
# W includes u; ordinary du dc dd Jacobian gives p³.
assert sy.simplify(p**3*W.subs({u:p*u,c:p*c,d:p*d},simultaneous=True)/W)==1/p
print("Integrated cutoff rescaling p^-1 verified; rank-two defect strictly positive.")
