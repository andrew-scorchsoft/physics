"""Exact all-momentum continuation of the first completion in low_k.py.

Run python all_k.py with NumPy and SymPy. The arithmetic of the positivity
test uses rational polynomials and integer Bernstein coefficients. The
coefficients of the deformation were found by numerical optimisation, but
no accuracy assumption about the optimiser is used. Run low_k.py as well
to check the first completion. Here only its algebraic identity is needed.

Assumptions and result
----------------------
Assume the symmetric JRR master problem and necessary Robin data stated in
finite_k.py, and the explicit two backgrounds of pair.py. This verifies a
positive spatial form for every real k>0 on each axis, conditional on those
inputs. In particular it excludes growing ingoing longitudinal modes. It
does not check the holographic boundary reduction, prove a spectral gap,
or treat nonlinear perturbations or deformed background families.

Second completion
-----------------
Use the variables of low_k.py through the first completion. Put

    m=k^2/q,  u=-C_b=T/q,  ell=b S/4,  Delta=m+b C,
    h=y/t,    r=beta/q,    X=(x,h,g),    xi=(x,h,r).

Then m_b=-ell m. Since t_b/t=-p l/2 and r=b u h+Delta g, we have
xi=J X. The derivative terms in low_k.py are exactly
v (xi_b+H X)^T P (xi_b+H X), with

    J = [[1,0,0], [0,1,0], [0,b u,Delta]]
    P = diag(S,u/m,1/m^2)
    H = [[b,0,1/2], [-m b S/(2 Delta),0,1],
         [m^2 S/(2 Delta),u(1+b ell),C+ell Delta]].

Call the remaining algebraic form X^T N X. In the notation of low_k.py,
N_xx=M+E, N_hh=u, N_gg=Delta, N_xh=b(u_b+ell u), N_hg=0 and
N_xg=-b S(v-b C+m S v/(4 Delta))/2.

Choose K=1+m/r0, with r0=67,30 for epsilon=0,1/10 respectively.
The rows of ZERO or TENTH divided by 10^8 give coefficients of A,B,E,J0
in powers b^(1,2,3,5,8) or b^(1,2,4,8) respectively. An absent J0 is zero.
These letters here denote just the polynomial entries in

    F = [[A/K,B/K,J0/K^2], [B/K,E/K,0], [J0/K^2,0,0]].

Add the total derivative (v xi^T F xi)_b to the integrand. Its integral
is zero since F(0)=0 and v(1)=0, with the stated endpoint conditions.
Completing the derivative squares again replaces the bracket by
xi_b+H X+P^(-1)F xi. The new algebraic matrix is

    V = N + J^T (v F)_b J - v(H^T F J + J^T F H)
          - v J^T F P^(-1) F J.

This is rational in b and m even though the physical q can be exponential.
In computing the derivative, m varies at fixed k. After differentiating we
prove positivity on the larger independent domain 0<=b<=1, 0<m<infinity.

Implementation
--------------
In build(), d=1-a b^2/2, c=d C, f=d v, s=d S, w=d^2 u, D=d Delta.
Local arrays N,F,G,T,H,V store the matrices above multiplied respectively
by d^3 D^2, K^2, d^2 K^3, d^2, d^3 D, d^6 D^2 K^4 s w. Here G denotes
(v F)_b and T denotes J. All factors are positive. We check the three
leading principal minors in reverse coordinate order.

For each polynomial of bidegree (n,k), set m=35 t/(1-t) and multiply by
(1-t)^k. This compactifies the problem without changing signs. Conversion
to tensor Bernstein coefficients is exact up to a common positive factor.
Bisect by de Casteljau at 1/2, clearing powers of 2 at each step. Nonnegative
coefficients with a positive entry give strict positivity inside each box.
The first and last rows and internal corners are checked for strictness on
subdivision edges as well. The m=0 edge (b>0) and the compactified high-m limit are also checked.
This provides the open neighbourhood used in the smooth sampling argument.
"""

from sympy.polys.rings import ring
from sympy import QQ
import math
from functools import lru_cache
import numpy as np
R,b,m=ring("b,m",QQ)

ZERO = [
    [160776027, -469110538, 600034383, -734116191, 369742813],
    [-105072514, 18897929, -8605791, 171845302, -119622514],
    [-335949266, 536914905, -262431031, -19323562, 42974840],
    [-53509430, 67860853, 14397264, -48559640, 17213419],
]
TENTH = [
    [-8054822, 242920618, -391184943, 144209640],
    [44, -222166876, 213410355, -57635533],
    [-268492640, 354547282, -120607255, -7817069],
]

def build(e, return_matrix=False):
    nums=TENTH if e else ZERO
    a=QQ(3,100)
    d=1-a*b**2/2
    C0=QQ(20021,7928)+3
    base=C0-4*b+b**3
    f=1-C0*(b**3/3-a*b**5/10)+b**4-QQ(106,600)*b**6+QQ(15,8000)*b**8
    c=base*d+e*f*b**3
    s=4*a+4*e*d*b**4
    def der(y,n):return y.diff(b)*d-n*y*d.diff(b)
    w=-der(c,1)
    P=b*b*s*c/2+2*b*w+2*c*d
    M=der(b*f*s,2)-b*b*f*s*d-der(P,2)
    D=m*d+b*c
    # N stores d^3 D^2 times the first algebraic remainder.
    N=np.full((3,3),R.zero,dtype=object)
    N[0,0]=M*D**2+s*m*(d**2*D**2-s*b**3*c*d*D/2+b*f*der(s,1)*D/2+s*f*(b*b*m*s*d+2*b*b*w+2*m*d*d)/8)
    N[0,1]=N[1,0]=b*(der(w,2)+w*b*s/4)*D**2
    N[0,2]=N[2,0]=-b*s*d*D*((f-b*c)*D+m*s*f/4)/2
    N[1,1]=w*d*D**2
    N[2,2]=D**3*d**2
    r=30 if e else 67
    K=1+m/r
    powers=[1,2,4,8] if e else [1,2,3,5,8]
    vals=[sum(QQ(int(u),10**8)*b**j for u,j in zip(row,powers)) for row in np.array(nums).reshape(-1,len(powers))]
    A,B,E,J=(vals+[R.zero])[:4]
    # Numerators of the correction F, its derivative, and the two maps.
    F=np.array([[A*K,B*K,J],[B*K,E*K,0*b],[J,0*b,0*b]],dtype=object)
    G=np.vectorize(lambda y:der(f,1)*y*K+f*((y.diff(b)*d-b*s*m*y.diff(m)/4)*K+b*s*m*y*K.diff(m)/2),otypes=[object])(F)
    T=np.array([[d*d,0,0],[0,d*d,0],[0,b*w,d*D]],dtype=object)
    H=np.array([[b*d**3*D,0,d**3*D/2],[-m*b*s*d**3/2,0,d**3*D],[m*m*s*d**3/2,w*(d+b*b*s/4)*D,(c*d+b*s*D/4)*d*D]],dtype=object)
    Z=F@T
    X=H.T@Z
    Y=Z.T@np.diag([d*w,m*d*d*s,m*m*s*w])@Z
    # The common multiplier d^6 D^2 K^4 s w is strictly positive.
    V=N*(d**3*K**4*s*w)+(T.T@G@T)*(K*D**2*s*w)-(X+X.T)*(f*K**2*D*s*w)-Y*(f*d*D**2)
    if return_matrix:
        return V
    v0,v1,v2=V[0,0],V[1,1],V[2,2]
    u0,u1,u2=V[1,2],V[0,2],V[0,1]
    # Use only the three minors starting from index 2
    return v2,v1*v2-u0*u0,v0*(v1*v2-u0*u0)-u2*(u2*v2-u1*u0)+u1*(u2*u0-u1*v1)

def convert(poly):
    n=poly.degree(b)
    k=poly.degree(m)
    X=np.zeros((n+1,k+1),dtype=object)
    d=math.lcm(*(int(q.denominator) for q in poly.values()))
    bn=[math.comb(n,i) for i in range(n+1)]
    bk=[math.comb(k,i) for i in range(k+1)]
    ld=math.lcm(*bn)*math.lcm(*bk)
    for (i,j),q in poly.items():
        X[i,j]=int(q.numerator)*(d//int(q.denominator))*(ld//(bn[i]*bk[j]))*35**j
    return pascal(n)@X
@lru_cache(None)
def pascal(n):return np.array([[math.comb(i,j) for j in range(n+1)] for i in range(n+1)],dtype=object)
def split(U,ax):
    if ax:U=U.T
    n=len(U)-1
    J=pascal(n)
    w=np.array([1<<(n-i) for i in range(n+1)],dtype=object)[:,None]
    L=(J@U)*w
    R=((J@U[::-1])*w)[::-1]
    return (L.T,R.T) if ax else (L,R)
def test(U,x=0.,y=0.,dx=1.,dy=1.,depth=0):
    if U.min()>=0:
        assert max(U[0])>0 and max(U[-1])>0
        if y>0: assert min(U[0,0],U[-1,0])>0
        if y+dy<1: assert min(U[0,-1],U[-1,-1])>0
        # Closed m=0 edge away from b=0 and the leading m coefficient.
        if y==0:
            assert U[-1,0]>0 and (x==0 or U[0,0]>0)
        if y+dy==1:
            assert min(U[0,-1],U[-1,-1])>0
        return 1
    if U[::len(U)-1,::U.shape[1]-1].min()<0 or depth>27:
        raise AssertionError((x,y,dx,dy,depth))
    ax=0 if 5*dx>3*dy else 1
    L,R=split(U,ax)
    dx=dx/(2-ax)
    dy=dy/(1+ax)
    return test(L,x,y,dx,dy,depth+1)+test(R,x+(1-ax)*dx,y+ax*dy,dx,dy,depth+1)

if __name__=='__main__':
    for e in [0,QQ(1,10)]:
        for poly in build(e):
            leaves=test(convert(poly))
            print('epsilon',e,'degrees',poly.degree(b),poly.degree(m),'positive rectangles',leaves)
