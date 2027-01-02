"""D459 exact shell, massless split, extra-mark power and topology fixtures."""
from fractions import Fraction as F
from itertools import product
from math import comb
import sympy as s

# Polynomial identities for antisymmetric generators, including different source.
for d in (3,4,6,10):
    x=s.Matrix(range(1,d+1))
    for seed in range(1,8):
        A=s.Matrix(d,d,lambda i,j:(i+1)*(j+seed)**2-(j+1)*(i+seed)**2)
        B=s.Matrix(d,d,lambda i,j:(i+2)**2*(j+seed)-(j+2)**2*(i+seed))
        assert A.T==-A and B.T==-B
        u=A*x; v=B*x; HA=x*u.T+u*x.T; TB=x*v.T+v*x.T
        assert s.trace(HA)==s.trace(TB)==0
        assert s.trace(HA.T*TB)==2*(x.dot(x))*u.dot(v)
        # Isotropic angular average of (A n)·(B n) = Tr(A^T B)/d.
        assert sum((A[:,i]).dot(B[:,i]) for i in range(d))==s.trace(A.T*B)
        # Gaussian constant metric moment proportional to A+A^T; linear odd.
        assert A+A.T==s.zeros(d)
print('28 skew tensor trace, contraction and isotropic moment checks pass')
# Tangent-centre restriction: full moment cancels, but imposing k_t=0 first
# leaves the normal covariance block of H_ai. Full d=10 minus normal d=6
# gives R^4 peak when the four-component delta is inserted before rescaling.
Omega=s.zeros(10); Omega[0,4]=3; Omega[4,0]=-3
normal_cov=s.diag(0,0,0,0,1,1,1,1,1,1)
full_moment=Omega*s.eye(10)+s.eye(10)*Omega.T
restricted=Omega*normal_cov+normal_cov*Omega.T
assert full_moment==s.zeros(10) and restricted[0,4]==3 and restricted[4,0]==3
assert 10-6==4
print('Full Gaussian moment versus fixed tangent-delta normal moment countercheck passes')


# Scalar radial identity and Gaussian shell/packet/long-short integrals.
r,R,L,P=s.symbols('r R L P',positive=True)
assert s.integrate(-r/R**2*s.exp(-r**2/(2*R**2)),(r,0,s.oo))==-1
packet=s.integrate(-r/R**2*s.exp(-r**2/(2*R**2)-r**2/(2*P**2)),(r,0,s.oo))
assert s.simplify(packet+P**2/(P**2+R**2))==0
assert s.limit(s.limit(packet,R,s.oo),P,s.oo)==0
assert s.limit(s.limit(packet,P,s.oo),R,s.oo)==-1
for d in (4,6,10):
    p=s.symbols('p',real=True); a=s.symbols('a',positive=True)
    # Product Gaussian E[p_i^2 exp(-L |p|^2/R²)] from one second and d-1 zeroth moments.
    zeroth=s.integrate(s.exp(-a*p*p/2),(p,-s.oo,s.oo))/s.sqrt(2*s.pi)
    second=s.integrate(p*p*s.exp(-a*p*p/2),(p,-s.oo,s.oo))/s.sqrt(2*s.pi)
    assert s.simplify(second*zeroth**(d-1)-a**(-F(d+2,2)))==0
    long=(-2*second*zeroth**(d-1)).subs(a,1+2*L/R**2)
    hard=-2-long
    assert s.limit(long,R,s.oo)==-2
    assert s.limit(R**2*hard,R,s.oo)==-2*(d+2)*L
print('Exact radial shell, noncommuting packet limits and full long/short massless split pass')

# Enumerate stable closed trees with two distinguished disk vertices and ≤2 bulk leaves.
def edges_from_prufer(seq,n):
    degree=[1]*n
    for v in seq: degree[v]+=1
    out=[]
    for v in seq:
        leaf=next(i for i in range(n) if degree[i]==1)
        out.append((leaf,v)); degree[leaf]-=1; degree[v]-=1
    out.append(tuple(i for i in range(n) if degree[i]==1)); return out
counts={}; branch=False
for nbulk in range(3):
    for nsphere in range(5):
        n=2+nsphere; count=0
        for seq in product(range(n),repeat=n-2):
            edges=edges_from_prufer(seq,n)
            degree=[0]*n
            for i,j in edges: degree[i]+=1; degree[j]+=1
            for marks in product(range(n),repeat=nbulk):
                ext=[marks.count(i) for i in range(n)]
                if all(degree[i]+ext[i]>=3 for i in range(2,n)):
                    count+=1
                    # Off-path sphere with degree 1 and both bulk marks is a possible bubble.
                    branch|=any(degree[i]==1 and ext[i]==2 for i in range(2,n))
        counts[(nbulk,nsphere)]=count
        if nsphere>nbulk: assert count==0
assert branch
assert counts[(2,2)]>0
print('Stable two-disk closed-tree counts through 4 spheres pass, including off-path bubble',counts)

# Extra B2,2 external budget: canonical bulk=4, two opens=2 each, metric=0.
assert 4+2*2+0-2*4==0
assert 12-2-8==2
for budget,margin in ((2,3),(4,1)):
    allowed=[(no,nc) for no in range(3) for nc in range(2) if 2*no+4*nc<=budget]
    assert allowed==({2:[(0,0),(1,0)],4:[(0,0),(0,1),(1,0),(2,0)]}[budget])
    # Finite monomial fixture; general inequality follows directly from E≤budget.
    nchecked=0
    for aa,bb,l,m in product(range(9),range(9),range(9),range(9)):
        if m>l or (l-m)%2: continue
        E=F(aa-bb)+F(3*l-m,2)
        if E>budget: continue
        assert all(E+j<6 for j in range(margin+1)); nchecked+=1
    print('Budget',budget,'moment margin',margin,'exact fixture count',nchecked)

# Shrinking screened gap with mR finite: the angular Gaussian torque response
# does not vanish uniformly in m. Check the exact limiting monotone integrand.
U,z=s.symbols('U z',positive=True)
response=U**2/(U+z*z)
assert s.limit(response,z,0)==U
assert s.limit(response,z,s.oo)==0
assert s.simplify(s.diff(response,z)+2*z*U**2/(U+z*z)**2)==0
print('Screened-gap response has distinct mR=0 and mR→∞ limits')
