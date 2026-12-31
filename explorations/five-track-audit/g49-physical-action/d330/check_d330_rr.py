"""Independent exact matrix/wedge and numerical checks for the D330 RR representative."""
import itertools, math
import sympy as sp
from scipy.integrate import quad
import numpy as np

I=sp.I
p=[sp.eye(2), -I*sp.Matrix([[0,1],[1,0]]), -I*sp.Matrix([[0,-I],[I,0]]), -I*sp.diag(1,-1)]

def signperm(p):
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))

# rect z=(x0+i*x1,x2+i*x3), brane2 anti1
dz=[sp.Matrix([1,0]),sp.Matrix([I,0]),sp.Matrix([0,1]),sp.Matrix([0,I])]
qder=[sp.BlockMatrix([[sp.zeros(2),v],[v.conjugate().T,sp.zeros(1)]]).as_explicit() for v in dz]
# path count by number of intervals occupied by heavy state (0 and 2).
weight={}
for cyc in itertools.product(range(3),repeat=4):
    seq=cyc+(cyc[0],)
    h=sum(i!=1 for i in seq)
    c=sum(signperm(perm)*sp.prod(qder[perm[j]][seq[j],seq[j+1]] for j in range(4)) for perm in itertools.permutations(range(4)))
    c=sp.simplify(c*(1 if cyc[0]<2 else -1))
    if c: weight[h]=weight.get(h,0)+c
assert weight=={4:12,3:4},weight
s=sp.symbols('s', positive=True)
integrand=sp.simplify(sum(c*s**(h-1)*(1-s)**(4-h)/(sp.factorial(h-1)*sp.factorial(4-h)) for h,c in weight.items()))
assert integrand==2*s**2
print('Duhamel exact weight',weight,'; integrand',integrand)

# ABS orientation check.
qder2=[sp.BlockMatrix([[sp.zeros(2),v],[v.conjugate().T,sp.zeros(2)]]).as_explicit() for v in p]
C=sp.zeros(4)
for perm in itertools.permutations(range(4)):
    M=qder2[perm[0]]*qder2[perm[1]]*qder2[perm[2]]*qder2[perm[3]]
    C+=signperm(perm)*M
C=sp.trace(sp.diag(1,1,-1,-1)*C)
# -1/(4 pi^2) * (C/24) integral pi^2
assert -C/96==1,(C,-C/96)
print('ABS numerator',C,'integrated charge',-C/96)

# numeric radial integral of rectangular density; nonnegative magnitude.
def rect_r_integrand(r):
    # 2π² r³ times magnitude 1/(2π²) ∫ s²e^{-sr²} ds
    if r==0: return 0
    return r**3*quad(lambda s:s*s*math.exp(-s*r*r),0,1,epsabs=1e-13)[0]
for R in [1,3,10,30]:
    rad=quad(rect_r_integrand,0,R,epsabs=1e-11)[0]
    exact=0.5-quad(lambda s:0.5*(1+s*R**2)*math.exp(-s*R**2),0,1)[0]
    assert abs(rad-exact)<1e-8
    print('positive magnitude inside',R,rad,'exact',exact)

# U(1) CS in coalesced profile: exterior radial density integrates to (1/2)p².
# Hopf potential f(r) a, f=H²/(H²+r²). d=-f f' p² dr.
for pnorm in [0,0.4,1]:
    for H in [0.1,1.,3.]:
        val=quad(lambda r:2*pnorm**2*H**4*r/(r*r+H*H)**3,0,np.inf)[0]
        assert abs(val-pnorm**2/2)<1e-9
print('coalesced residual CS radial integration passed')
