"""Independent exact theta saddle and reconstructed positive p10 charge-one asymptotic.

This is a regulated leading-worldvolume calculation; not the full IIB coefficient.
"""
import itertools
import math
import numpy as np
import sympy as s
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

R=s.Rational
t1,t2,t3=s.symbols("t1 t2 t3", real=True)
S=s.Matrix([[t1+t3,t3],[t3,t2+t3]])
c=[s.Matrix([1,0]),s.Matrix([0,1]),s.Matrix([1,1])]
# Exact boundary saddle branches: each of three faces, either charged surviving edge, both signs.
branches=[]
for collapsed in range(3):
    keep=[j for j in range(3) if j!=collapsed]
    P=s.Matrix.vstack(*(c[j].T for j in keep))
    assert abs(P.det())==1
    b=s.symbols("b", positive=True)
    for charged in range(2):
        for sign in (-1,1):
            a=s.zeros(2,1)
            a[charged]=sign
            n=P.inv()*a
            d=P.T*a
            ts=[s.S(0)]*3
            ts[keep[charged]]=1
            ts[keep[1-charged]]=b
            assert (n.T*d)[0]==1
            assert s.simplify(S.subs(dict(zip([t1,t2,t3],ts)))*n-d)==s.zeros(2,1)
            branches.append((tuple(n),tuple(d)))
assert len(set(branches))==12

# Check all small integer charge-one pairs via exact 1-dimensional linear feasibility.
# Solve the two equations for edge lengths by taking one coordinate free.
def positive_intersection(n,d):
    a1,a2=n
    M=s.Matrix([[a1,0,a1+a2],[0,a2,a1+a2]])
    assert M.rank()==2
    sol=next(iter(s.linsolve((M,s.Matrix(d)),[t1,t2,t3])))
    vset=set().union(*(v.free_symbols for v in sol))
    assert len(vset)==1
    v=vset.pop()
    lo,hi=-s.oo,s.oo
    for z in sol:
        m=s.diff(z,v)
        b=z.subs(v,0)
        if m==0:
            if b<=0:return False
        elif m>0:lo=max(lo,-b/m)
        else:hi=min(hi,-b/m)
    return lo<hi

nrange=range(-4,5)
tested=0
for n in itertools.product(nrange,repeat=2):
    for d in itertools.product(nrange,repeat=2):
        if sum(a*b for a,b in zip(n,d))==1:
            assert not positive_intersection(n,d),(n,d)
            tested+=1

# Positive interior solutions for all higher charges.
for k in range(2,21):
    n=s.Matrix([1,0])
    d=s.Matrix([k,1])
    assert S.subs({t1:k-1,t2:R(7,5),t3:1})*n==d
    assert (n.T*d)[0]==k

# Rank-one corners and the minimum scalar action.
e,b=s.symbols("e b", positive=True)
for edge in range(3):
    # c[edge] dot n = 1, d = c[edge]
    if edge==0:n=s.Matrix([1,b])
    elif edge==1:n=s.Matrix([b,1])
    else:n=s.Matrix([b,1-b])
    d=c[edge]
    assert (n.T*d)[0]==1
    ts=[e,e,e]
    ts[edge]=1
    q=((n.T*S*n)[0]+(d.T*S.inv()*d)[0]-2).subs(dict(zip([t1,t2,t3],ts)))
    assert s.limit(s.cancel(q),e,0,dir="+")==0

# Charged edge basis (c,d) of D362. Transform n,d with det-one (up to sign) matrix.
P=s.Matrix([[0,1],[1,1]])
u,c0,d0=s.symbols("u c d", positive=True)
Ss=S.subs({t1:u,t2:c0,t3:d0})
T=(P.inv().T*Ss*P.inv()).applyfunc(s.simplify)
assert T==s.Matrix([[c0+u,-u],[-u,d0+u]])
A,B,C,j=s.symbols("A B C j", real=True)
Z=s.Matrix([[A,C],[C,B]])
sigma=B-C*C/A
N=s.Matrix([1,0]); D=s.Matrix([1,j])
assert s.cancel((N.T*Z*N)[0]+(D.T*Z.inv()*D)[0]-A-1/A-(j-C/A)**2/sigma)==0

# The local compact saddle with u=C' as nonnegative collapsed-edge parameter:
# W=u/(u+g)*det(S)^−2; normal at fixed A,B gives (1+b)/b³.
W=u/(u+c0*d0/(c0+d0))*T.det()**-2
normal=s.diff(W,u).subs(u,0).subs({c0:1,d0:b})
assert s.simplify(normal-(1+b)/b**3)==0

# Integral coefficient from four signed face branches (dimensionless, before (4π)^−4 ℓ^−1).
a=s.symbols("a", positive=True)
lead=s.integrate((1+b)/b**R(5,2),(b,a,s.oo))*2/s.pi
expected=2/s.pi*(2/s.sqrt(a)+R(2,3)/a**R(3,2))
assert s.simplify(lead-expected)==0
for af in (0.2,0.4,0.7):
    val=quad(lambda z:(1+z)/z**2.5,af,np.inf)[0]*2/math.pi
    assert abs(val/float(expected.subs(a,af))-1)<1e-9

# Independent compact-saddle numerical integral (no Gaussian expansion used in integrand).
# For n'=e1,d'=e1, A=c+u, Schur sigma=b+u−u²/A; change X=√y(A−1), Z=√y u.
# Compact neutral strip b∈[a,R], evaluate √y e^(2πy) times the branch integral.
# A∈[a,∞) and u≤A−a, other integration tails exponential. Truncated X,Z at large
# multiples of natural widths; direct comparison to exact compact coefficient.
nodes,weights=leggauss(100)
def gl(a,b):
    return (a+b)/2+(b-a)/2*nodes, (b-a)/2*weights
def compact_branch(y,af=0.3,Rf=3.0):
    sy=math.sqrt(y)
    xs,xw=gl(max(-8,(af-1)*sy),8)
    bs,bw=gl(af,Rf)
    total=0.
    for x,wx in zip(xs,xw):
        A0=1+x/sy
        zlim=min((A0-af)*sy,8*math.sqrt(Rf))
        if zlim<=0:continue
        zs,zw=gl(0,zlim)
        U=zs[:,None]/sy
        B0=bs[None,:]
        C0=A0-U
        g=C0*B0/(C0+B0)
        sig=B0+U-U*U/A0
        qx=x*x/A0
        qz=(zs[:,None]/A0)**2/sig
        W0=sy*U/(U+g)*(A0*sig)**(-2.5)
        total+=wx*np.sum(zw[:,None]*bw[None,:]*W0*np.exp(-math.pi*(qx+qz)))
    return total
exact=quad(lambda z:(1+z)/z**2.5,0.3,3.0)[0]/(2*math.pi)
vals=[compact_branch(y) for y in (200,800,3200,12800,51200,204800)]
assert abs(vals[-1]/exact-1)<0.005
# Initial 12800 run was still 1.36% below the limit; preserve this diagnostic.
assert 0.98<vals[3]/exact<0.99
assert abs(vals[-1]-exact)<abs(vals[0]-exact)
print(f"exact integer charge-one feasibility pairs tested: {tested}; 12 face branches; rank-one checks pass")
print("compact direct-quadrature values:",vals,"asymptotic:",exact)
print("full fixed-cutoff four-branch coefficient:",expected)
