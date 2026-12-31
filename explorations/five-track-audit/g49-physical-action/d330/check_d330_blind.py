import math
from itertools import permutations
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
from scipy.special import gammainc

# Algebra: forms left of graded matrices. Parity of F1 matrix is odd.
def coefficient(T, deriv):
    m,n=T.shape; d=m+n
    L=np.block([[np.zeros((m,m)),T],[T.conj().T,np.zeros((n,n))]])
    F0=-(L@L)
    G=[1j*np.block([[np.zeros((m,m)),D],[D.conj().T,np.zeros((n,n))]]) for D in deriv]
    H=np.zeros((16*d,16*d),complex)
    for mask in range(16):
        H[mask*d:(mask+1)*d,mask*d:(mask+1)*d]=F0
        for i in range(4):
            if mask & (1<<i): continue
            # forms-left expansion, (dx_i G_i)(dx_I M)=
            # (-1)^{deg(I)}(-1)^(#I<i) dx_{I+i} G_i M.
            s=(-1)**(mask.bit_count()+(mask & ((1<<i)-1)).bit_count())
            j=mask | (1<<i)
            H[j*d:(j+1)*d,mask*d:(mask+1)*d]+=s*G[i]
    # coefficient in exp(F) acting on constant basis and supertrace
    M=expm(H)[15*d:16*d,0:d]
    return (np.trace(M[:m,:m])-np.trace(M[m:,m:]))/((2j*np.pi)**2)

def column(x,u,A=np.eye(4)):
    z=A@x; T=u*np.array([[z[0]+1j*z[1]],[z[2]+1j*z[3]]])
    D=[u*np.array([[A[0,i]+1j*A[1,i]],[A[2,i]+1j*A[3,i]]]) for i in range(4)]
    return T,D

def ball(u,R):
    tau=(u*R)**2
    return -.5+(2-(tau+2)*np.exp(-tau))/(2*tau)
def pred(x,u,A=np.eye(4)):
    tau=u*u*np.linalg.norm(A@x)**2
    integ=quad(lambda t:t*t*np.exp(-tau*t),0,1,epsabs=1e-13)[0]
    return -u**4/(2*np.pi**2)*integ*np.linalg.det(A)

# Arbitrary-r inputs and one orientation-reversing anisotropic map.
rng=np.random.default_rng(330)
A=np.array([[1,.2,.1,0],[0,2,.3,.1],[0,0,.6,-.2],[0,0,0,-1.4]])
for u in [.4,1.3,2.1]:
    for x in [np.zeros(4),np.array([.8,0,0,0]),rng.normal(size=4)]:
        for B in [np.eye(4),A]:
            T,D=column(x,u,B)
            lhs=coefficient(T,D); rhs=pred(x,u,B)
            assert abs(lhs-rhs)<1e-10,(u,x,lhs,rhs)
print("direct 16×3 exterior coefficient checks passed")
for u,R in [(0.25,.75),(1,2),(2,3)]:
    q=quad(lambda r:2*np.pi**2*r**3*pred(np.array([r,0,0,0]),u),0,R,epsabs=1e-11)[0]
    assert abs(q-ball(u,R))<1e-11,(q,ball(u,R))
q=quad(lambda r:2*np.pi**2*r**3*pred(np.array([r,0,0,0]),1),0,100,epsabs=1e-10)[0]
assert abs(q-ball(1,100))<1e-10
# Full exact radial integral via interchanging the t integral; finite radius checks avoid numerical infinity.
print("ball checks passed; radius 100:",q,"full: -1/2")
# AMO ABS square profile with sigma=(1,-i tau_i). It has integer RR charge magnitude 1.
p=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.array([[1,0],[0,-1]],complex)]
sig=[np.eye(2,dtype=complex)]+[-1j*t for t in p]
for x in [rng.normal(size=4),np.zeros(4)]:
    u=1.3
    q=sum(c*s for c,s in zip(x,sig))
    lhs=coefficient(u*q,[u*s for s in sig]); rhs=u**4/np.pi**2*np.exp(-u*u*np.linalg.norm(x)**2)
    print("ABS square normalized density ratio:",lhs/rhs)
    assert abs(abs(lhs/rhs)-1)<1e-10
print('All tests passed')
from scipy.linalg import null_space
# q is AMO quaternion orientation; left action makes density rotationally invariant.
# Evaluate at two radii and fit the two independent weights exp(-tau), J2(tau).
for k,w in [(1,np.array([1,0],complex)),(2,np.array([1,0,0,0],complex)),(2,np.ones(4,complex)*.5),(2,np.array([np.sqrt(.8),0,0,np.sqrt(.2)])),(2,np.array([2**-.5,0,0,2**-.5])),(3,np.array([2**-.5,0,0,2**-.5,0,0]))]:
    K=null_space(w.conj()[None,:])
    ds=[np.kron(np.eye(k),s)@K for s in sig]
    pvec=np.array([np.vdot(w,np.kron(np.eye(k),s)@w).real for s in p]); pp=np.dot(pvec,pvec)
    ta=[.4,3.,8.]
    vals=np.array([coefficient(np.sqrt(tau)*K,ds).real*np.pi**2 for tau in ta])
    B=np.array([[np.exp(-tau), quad(lambda t:t*t*np.exp(-tau*t),0,1)[0]] for tau in ta])
    ab=np.linalg.lstsq(B,vals,rcond=None)[0]
    # Integral of each weight times u^4/pi^2 is 1 in R4, as t^2 cancels Gaussian.
    print('Coalesced k',k,'p²',pp,'weights',ab,'sum',sum(ab),'expected',k-pp/2,'error',np.linalg.norm(vals-B@ab))
    assert abs(sum(ab)-(k-pp/2))<1e-9
    assert np.linalg.norm(vals-B@ab)<1e-9
# Independent exact symbolic check on Schmidt normal form. No polynomial fit.
import sympy as sp
from itertools import product
a,b=sp.symbols('a b',real=True)
sigsym=[sp.eye(2),sp.Matrix([[0,-sp.I],[-sp.I,0]]),sp.Matrix([[0,-1],[1,0]]),sp.diag(-sp.I,sp.I)]
W=sp.Matrix([a,0,0,b])
K=sp.Matrix([[0,0,b],[1,0,0],[0,1,0],[0,0,-a]])
B=[sp.kronecker_product(sp.eye(2),s)@K for s in sigsym]
Fs=[sp.BlockMatrix([[sp.zeros(4),s],[s.conjugate().T,sp.zeros(3)]]).as_explicit() for s in B]
P0=sp.diag(W*W.T,sp.zeros(3)); P1=sp.eye(7)-P0
G=sp.diag(*([1]*4+[-1]*3))
# Reduce in quotient a²+b²=1 after all matrix products; exactly homogeneous ring reduction.
base=[sp.Integer(0)]*5
# One light vertex cyclic rotation duplicates all j=1 patterns.
for perm in permutations(range(4)):
    sign=(-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
    f0,f1,f2,f3=[Fs[j] for j in perm]
    base[4]+=sign*sp.trace(G*P1*f0*P1*f1*P1*f2*P1*f3)/4
    # 4 cyclic alternatives; use only first light start, equivalent to total /4.
    base[3]+=sign*sp.trace(G*P0*f0*P1*f1*P1*f2*P1*f3)
    base[2]+=sign*sp.trace(G*P0*f0*P1*f1*P0*f2*P1*f3)/2
def reduce(e): return sp.rem(sp.Poly(sp.expand(e),b),sp.Poly(b*b+a*a-1,b)).as_expr().expand()
for m,expected in [(4,-12-12*(2*a*a-1)**2),(3,-12+8*(2*a*a-1)**2),(2,0)]:
    actual=reduce(base[m]);diff=reduce(actual-expected)
    print("exact Schmidt C",m,actual,"difference",diff)
    assert diff==0
# Independent exact radial exterior line integral from the coalesced finite AMO profile.
r,h,p2,R=sp.symbols('r h p2 R',positive=True)
radial=2*p2*h**4*r/(r*r+h*h)**3
I=sp.integrate(radial,(r,0,R))
assert sp.simplify(I-p2/2*(1-h**4/(R*R+h*h)**2))==0
assert sp.limit(I,R,sp.oo)==p2/2
print("exact coalesced smooth Berry RR charge:",sp.limit(I,R,sp.oo))
