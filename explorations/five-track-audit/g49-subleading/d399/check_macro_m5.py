"""Exact algebra and independent numerical checks of the auxiliary shape Ward identity."""
import itertools
import math
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import kv, kve

# Two independent torus shapes. The quadratic action uses both unit-determinant metrics.
x, y, U, v, t = sp.symbols("x y U v t", real=True, positive=True)
m1, m2, n1, n2 = sp.symbols("m1 m2 n1 n2", real=True)
G = sp.Matrix([[1,U],[U,U**2+v**2]])/v
m = sp.Matrix([m1,m2]); n = sp.Matrix([n1,n2])
lam = ((m-x*n).T*G*(m-x*n))[0]/y + y*(n.T*G*n)[0]
def delta(f, a, b):
    return sp.expand(b**2*(sp.diff(f,a,2)+sp.diff(f,b,2)))
assert sp.simplify(delta(lam,x,y)-2*lam)==0
assert sp.simplify(delta(lam,U,v)-2*lam)==0
assert sp.simplify(y**2*(sp.diff(lam,x)**2+sp.diff(lam,y)**2)-
                   v**2*(sp.diff(lam,U)**2+sp.diff(lam,v)**2))==0

# Change of variables from positive edge lengths, measure Jacobian and weight.
V = sp.symbols("V", positive=True)
S = V*G
u,c,d = S[0,0]-S[0,1],S[1,1]-S[0,1],S[0,1]
jac = sp.simplify(sp.Matrix([u,c,d]).jacobian([V,U,v]).det())
assert sp.simplify(jac**2-(2*V**2/v**2)**2)==0
q=sp.simplify((u*u+c*c+d*d)/V**2)
assert sp.simplify(delta(q,U,v)-6*q-6)==0
assert sp.simplify(-v*sp.diff(q,U).subs(U,0)-2*(v+1/v))==0
a,b,e=sp.symbols("a b e", positive=True)
D=a*b+a*e+b*e
assert sp.simplify((a*(b+e)+b*(a+e)+e*(a+b))/D-2)==0
# Finite polynomial Casimir. These are the hyperboloid coordinates.
X=[(1+U**2+v**2)/(2*v),(1-U**2-v**2)/(2*v),U/v]
eta=[1,-1,-1]
for i in range(3):
    assert sp.simplify(delta(X[i],U,v)-2*X[i])==0
    for j in range(3):
        assert sp.simplify(v**2*(sp.diff(X[i],U)*sp.diff(X[j],U)+
              sp.diff(X[i],v)*sp.diff(X[j],v))-X[i]*X[j]+(eta[i] if i==j else 0))==0
assert sp.simplify(X[0]**2-X[1]**2-X[2]**2-1)==0

# Rank-two modular integral independently evaluated over F, not by unfolding.
def divisors(n): return [d for d in range(1,n+1) if n%d==0]
def sum_rank2_expected(t):
    return 4/t*sum(sum(divisors(N))/N*math.exp(-2*math.pi*t*N) for N in range(1,25))
M=np.array([k for k in itertools.product(range(-4,5),repeat=4)
            if k[0]*k[3]-k[1]*k[2]!=0],float)
m,n=M[:,:2],M[:,2:]
def rank2_theta(u,v,t,x,y):
    A=m-x*n
    L=((A[:,0]+u*A[:,1])**2/v+v*A[:,1]**2)/y
    L+=y*((n[:,0]+u*n[:,1])**2/v+v*n[:,1]**2)
    return np.exp(-math.pi*t*L).sum()
for tau in [(0.0,1.1),(.27,1.4)]:
    t0=1.0
    numeric=quad(lambda u: quad(lambda v: rank2_theta(u,v,t0,*tau)/v**2,
                           math.sqrt(1-u*u),12,epsabs=1e-10)[0],-.5,.5,epsabs=1e-9)[0]
    exact=sum_rank2_expected(t0)
    assert abs(numeric/exact-1)<1e-6,(numeric,exact)
    print("rank-two F integral",tau,numeric,"exact",exact)

# Rank-one signed sum in an unfolded strip. Scaled by e^(2 pi k y).
def theta1_k(s,k,y):
    return math.sqrt(y/s)*sum(2*math.exp(-math.pi*y*(s*n*n+(k/n)**2/s-2*k))
                              for n in divisors(k))
for k in (1,2,4,7):
    for yy in (1.3,4.4):
        J=quad(lambda s: theta1_k(s,k,yy),0,np.inf,epsabs=1e-10)[0]
        assert abs(J-2*sum(1/n for n in divisors(k)))<2e-9
print("rank-one unfolding exact for k=1,2,4,7")

# Nonzero charge-one edge Bessel source, scaled by e^(2 pi y).
pairs=np.array([k for k in itertools.product(range(-5,6),repeat=4)
                if k[0]*k[2]+k[1]*k[3]==1],float)
n,w=pairs[:,:2],pairs[:,2:]
for tt in (.7,1.0,1.5):
    A=tt*n[:,1]**2+w[:,0]**2/tt
    B=tt*n[:,0]**2+w[:,1]**2/tt
    C=np.sqrt(A*B)
    assert np.count_nonzero(np.isclose(C,1))==4
    assert C[~np.isclose(C,1)].min()>=math.sqrt(1+min(tt**2,tt**-2))-1e-10
    for yy in (4,10,40):
        z=2*math.pi*yy*C
        result=2*yy/tt*np.sum((np.sqrt(B/A)+np.sqrt(A/B))*kve(1,z)*
                                 np.exp(-2*math.pi*yy*(C-1)))
        limit=4*(1+tt**-2)
        print("edge t,y,scaled/sqrt(y),limit",tt,yy,result/math.sqrt(yy),limit)
        if yy==40: assert abs(result/math.sqrt(yy)/limit-1)<.002
    # Independent positive v quadrature, for all finite n,w in same test.
    yy=3.5
    exact=2*yy/tt*np.sum((np.sqrt(B/A)+np.sqrt(A/B))*kve(1,2*math.pi*yy*C)*np.exp(-2*math.pi*yy*(C-1)))
    def integrand(log_v):
        v0=math.exp(log_v)
        return yy/tt*(v0+1/v0)*np.exp(-math.pi*yy*(A*v0+B/v0-2)).sum()
    num=quad(integrand,-12,12,epsabs=2e-9)[0]
    assert abs(num/exact-1)<1e-9
print("All macro M5 checks passed")
