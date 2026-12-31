"""Two-loop theta Schwinger lattice: exact rank identity and boundary test.
This is a scalar compact-patch diagnostic, NOT a worldvolume tensor amplitude.
"""
import sympy as s
import numpy as np
from numpy.polynomial.legendre import leggauss
from itertools import product
n1,n2=s.symbols('n1 n2', real=True)
J=s.Matrix([[n1,0,n1+n2],[0,n2,n1+n2]])
print('theta 2x2 minors:',[s.det(J[:,[i,j]]) for i,j in [(0,1),(0,2),(1,2)]])
assert J[:,[0,1]].det()==n1*n2
for n in product(range(-8,9),repeat=2):
    if n!=(0,0): assert J.subs(dict(zip((n1,n2),n))).rank()==2
A,B,C,d1,d2=s.symbols('A B C d1 d2',real=True)
S=s.Matrix([[A,C],[C,B]]);n=s.Matrix([n1,n2]);d=s.Matrix([d1,d2])
assert s.simplify((n.T*S*n+d.T*S.inv()*d-(S*n-d).T*S.inv()*(S*n-d)-2*n.T*d)[0])==0
# n=d=(1,0): boundary saddle A=1,C=0, B>0
q=s.factor(((S*n-d).T*S.inv()*(S*n-d))[0].subs({n1:1,n2:0,d1:1,d2:0}))
x,z,t,k=s.symbols('x z t k',real=True)
scaled=q.subs({A:1+t*x,C:t*z})/t**2
assert s.simplify(s.limit(scaled,t,0)-(x*x+z*z/B))==0
assert s.simplify(s.limit((scaled-x*x-z*z/B)/t,t,0)+x**3+2*x*z*z/B)==0
weight=(1+k*t*z)/s.sqrt((1+t*x)*B-t*t*z*z)
assert s.simplify(s.diff(weight,t).subs(t,0)-(k*z-x/2)/s.sqrt(B))==0
# Integrate the even first correction (other terms are odd in x).
expected=(2**1.5-1)*2/(3*np.pi)
# ratio [I(1)-I(0)]/I(0) ~ u*expected. Use fixed quadrature in rescaled normal x,z.
nodes,weights=leggauss(80)
def integrate(y,kappa):
    u=1/np.sqrt(y)
    # tails beyond |X|,Z=9 irrelevant at these Gaussian scales; actual compact region enforced
    xmax=min(9,.25/u)
    X=(nodes*xmax)[:,None,None]; W1=(weights*xmax)[:,None,None]
    Z=((nodes+1)*xmax/2)[None,:,None]; W2=(weights*xmax/2)[None,:,None]
    B=(1.5+nodes/2)[None,None,:]; W3=(weights/2)[None,None,:]
    A=1+u*X; C=u*Z; D=A*B-C*C
    Q=(B*X*X-2*u*X*Z*Z+A*Z*Z)/D
    return np.sum(W1*W2*W3*(1+kappa*u*Z)*np.exp(-np.pi*Q)/np.sqrt(D))
last=None
for y in [64.,256.,1024.,4096.,16384.]:
    I0=integrate(y,0);I1=integrate(y,1)
    rel=np.sqrt(y)*(I1/I0-1)
    print(y,I0,rel,expected);last=rel
assert abs(I0-.5)<1e-4
assert abs(last-expected)<2e-5
print('rank, square completion, transverse expansion and one-sided half-order diagnostic pass')
