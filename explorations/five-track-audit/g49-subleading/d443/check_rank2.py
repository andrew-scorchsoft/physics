"""D443 finite-band trace algebra and angular-lift consistency checks.

These checks do not establish integration convergence or physical source matching.
"""
import random
import math
import sympy as S

# Integer Laurent polynomials of 2x2 matrices, no floating arithmetic.
zero=(0,0,0,0)
I=(1,0,0,1)
def add(A,B):
    C=A.copy()
    for n,a in B.items():
        b=C.get(n,zero); C[n]=tuple(x+y for x,y in zip(a,b))
    return {n:a for n,a in C.items() if a!=zero}
def smul(A,c):
    return {n:tuple(c*x for x in a) for n,a in A.items() if c and a!=zero}
def mprod(a,b):
    x,y,z,w=a; p,q,r,t=b
    return (x*p+y*r,x*q+y*t,z*p+w*r,z*q+w*t)
def mul(A,B):
    C={}
    for n,a in A.items():
        for m,b in B.items():
            j=n+m; c=C.get(j,zero); d=mprod(a,b)
            C[j]=tuple(x+y for x,y in zip(c,d))
    return {n:a for n,a in C.items() if a!=zero}
def comm(A,B): return add(mul(A,B),smul(mul(B,A),-1))
def trace0(A):
    a=A.get(0,zero); return a[0]+a[3]
def shift(A,m): return {n+m:a for n,a in A.items()}
def outband(A,N): return {n:a for n,a in A.items() if abs(n)>N}
def deriv(A): return {n:tuple(n*x for x in a) for n,a in A.items() if n}
rng=random.Random(443)
def randint(): return rng.randint(-3,3)
def randmat(): return tuple(randint() for _ in range(4))
def offdiag(): return (0,randint(),randint(),0)

N=2
for z in range(300):
    O={n:offdiag() for n in range(-N,N+1) if n}
    T={0:(randint(),0,0,randint())}
    D={0:(randint(),0,0,randint())}
    n=rng.randint(-N,N)
    dT=smul(comm(O,T),-1); dD=smul(comm(O,D),-1)
    T1=add(T,dT); D1=shift(add(D,dD),n)
    assert not comm(T1,D1), "diagonal first-order rotations commute"
    E=outband(D1,N)
    X0={0:randmat()}
    Y={n:randmat() for n in range(-N,N+1) if n}
    assert trace0(mul(X0,comm(T,E)))==0
    assert trace0(mul(X0,comm(dT,E)))==0
    assert trace0(mul(Y,comm(T,E)))==0
    assert trace0(mul(T1,deriv(E)))==0
    assert trace0(mul(T1,comm(X0,E)))==0
    # Outside-support fundamental, represented as first matrix column.
    F={0:(1,0,0,0)}
    m={n:(0,0,1,0)}
    assert not mul(F,m)
    F1=add(F,smul(comm(O,F),-1))
    m1=add(m,smul(mul(O,m),-1))
    assert mul(F1,m1)==mul(comm(O,F),mul(O,m))
    lost=outband(mul(O,m),N)
    w={j:randmat() for j in range(-N,N+1)}
    assert trace0(mul(w,mul(F,lost)))==0, "constant diagonal projection orthogonality"

s,r=S.symbols("s r",positive=True)
sx=S.Matrix([[0,1],[1,0]])
sy=S.Matrix([[0,-S.I],[S.I,0]])
sz=S.diag(1,-1)
# Integral cos^2(t)=1/2, mode T=sz/sqrt(2), M=sy*cos(t)/sqrt(2).
assert S.simplify(S.trace((sz/S.sqrt(2))*(sx*sy-sy*sx)/S.sqrt(2))*s/2)==S.I*s

for k in range(1,16):
    for rep in range(100):
        phases=[0.]+[rng.random()*2*math.pi for _ in range(k)]
        angles=sorted(phases)
        gaps=[((angles[(i+1)%len(angles)]-angles[i])%(2*math.pi),angles[i]) for i in range(len(angles))]
        gap,start=max(gaps)
        cut=(start+gap/2)%(2*math.pi)
        lift=lambda a: a+ (2*math.pi if a<cut else 0.)
        a0=lift(0.)
        H=[lift(a)-a0 for a in phases]
        eta=2*math.pi/(k+1)
        assert max(H)-min(H)<=2*math.pi-eta+1e-12
        for u in H:
            for v in H:
                # |2πn+u-v| is minimized among nonzero n at ±1.
                assert min(abs(2*math.pi+u-v),abs(-2*math.pi+u-v))>=eta-1e-10
print("D443 rank-two Laurent identities, exact longitudinal obstruction and angular-lift checks passed")
