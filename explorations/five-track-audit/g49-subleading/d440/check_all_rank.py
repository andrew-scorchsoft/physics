"""Exact fixed-rank trace-cut checks, hierarchy accounting and known JK arithmetic.
This does not verify the H1 action/cycle or its antecedent B1 estimates.
"""
from fractions import Fraction as F
from random import Random
from math import factorial

rng = Random(523)
Z = (0, 0)

def add(a, b):
    return a[0]+b[0], a[1]+b[1]

def neg(a):
    return -a[0], -a[1]

def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

def conj(a):
    return a[0], -a[1]

def ns(a):
    return a[0]**2+a[1]**2

def gs(xs):
    z = Z
    for x in xs:
        z = add(z, x)
    return z

def mat(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]

def prod(X, Y):
    return mat(len(X), lambda i,j: gs(mul(X[i][l], Y[l][j]) for l in range(len(X))))

def comm(X, Y):
    U,V=prod(X,Y),prod(Y,X)
    return mat(len(X),lambda i,j:add(U[i][j],neg(V[i][j])))

def fn2(X):
    return sum(ns(x) for row in X for x in row)

def tr(X):
    return gs(row[i] for i,row in enumerate(X))

def random_matrix(n, scale, hermitian):
    def f(i,j):
        m=scale**2 if i//3==j//3 else 1
        return m*(rng.randrange(9)-4),m*(rng.randrange(9)-4)
    if not hermitian:
        return mat(n,f)
    X=mat(n,lambda i,j: Z)
    for i in range(n):
        for j in range(i,n):
            a,b=f(i,j)
            x=(a,b if i!=j else 0)
            X[i][j],X[j][i]=x,conj(x)
    return X

def trace_checks():
    checks=gaps=zeros=nonzero=0
    for k in range(1,13):
        for z in range(100):
            R=10**(z%5)
            center=10**(z%10)
            a=sorted((i//3)*R**2+R*rng.randrange(5)+center for i in range(k))
            A=mat(k,lambda i,j:(a[i],0) if i==j else Z)
            B=random_matrix(k,R,z%2==0)
            D=B if z%7==0 else random_matrix(k,R,z%2==0)
            AB,AD,BD=comm(A,B),comm(A,D),comm(B,D)
            u,v,w=fn2(AB),fn2(AD),fn2(BD)
            T=tr(prod(A,BD))
            assert 12*ns(T)**2 <= k*(k*k-1)*u*v*w
            if z%2==0:
                assert T[0]==0
            tau=Z
            for j in range(k-1):
                g=a[j+1]-a[j]
                if g==0:
                    zeros+=1
                    continue
                s=gs(BD[i][i] for i in range(j+1,k))
                tau=add(tau,mul((g,0),s))
                assert g**4*ns(s)<=u*v and ns(s)<=k*w
                gaps+=1
            assert T==tau
            assert sum((j-i)**2 for i in range(k) for j in range(i+1,k)) == F(k*k*(k*k-1),12)
            checks+=1
            nonzero+=ns(T)>0
    # Jz has equally spaced eigenvalues and the ladder coefficients squared
    # are j(k-j).  The phase and norm follow exactly from the ladder algebra.
    for k in range(1,101):
        a=[F(2*i-k+1,2) for i in range(k)]
        l2=[j*(k-j) for j in range(k+1)]
        S=F(k*(k*k-1),12)
        assert sum(x*x for x in a)==S
        assert F(sum(l2),2)==S
        assert all(F(l2[i]-l2[i+1],2)==a[i] for i in range(k))
        if k>1:
            assert S**4==F(k*(k*k-1),12)*S**3
        # n Pauli triples; ratio to the fourth power k/4, not uniform.
        n=k
        assert F((4*n)**4,(8*n)**3)==F(n,2)
    print("trace cases, positive/repeated gaps, nonzero traces:",checks,gaps,zeros,nonzero)

def partition_tree(S, near=True, root=True):
    # near may have one same-rank far child, but no same-rank near child;
    # after becoming pure far, every split strictly reduces the rank.
    k=len(S)
    if near and rng.randrange(5)==0:
        return (S,near,[partition_tree(S,False,False)])
    if k==1 or rng.randrange(4)==0:
        return (S,near,[])
    cut=sorted(rng.sample(range(1,k),rng.randrange(1,min(k-1,4)+1)))
    edges=[0]+cut+[k]
    return (S,near,[partition_tree(S[i:j],near and bool(rng.randrange(2)),False)
                    for i,j in zip(edges,edges[1:])])

def frame_checks():
    count=0
    for k in range(1,49):
        for _ in range(30):
            tree=partition_tree(list(range(k)))
            theta=[]; lam=[]; offdiag=leaves=0
            def ident(S):
                return tuple(int(i in S) for i in range(k))
            def contrast(A,B):
                return tuple(len(B)*int(i in A)-len(A)*int(i in B) for i in range(k))
            def contrasts(sets):
                A=[]; out=[]
                for B in sets:
                    if A:
                        out.append(contrast(A,B))
                    A=A+B
                return out
            def visit(node,parent_near=True):
                nonlocal offdiag,leaves
                S,near,children=node
                if not near and parent_near:
                    lam.append(ident(S))
                if not children:
                    leaves+=1
                    # Complete diagonal frame inside the leaf, plus Hermitian off-diagonal.
                    inner=contrasts([[i] for i in S])
                    theta.extend(inner)
                    lam.extend(inner)
                    if near:
                        lam.append(ident(S))
                    offdiag+=len(S)*(len(S)-1)
                    return
                sets=[c[0] for c in children]
                current=contrasts(sets)
                theta.extend(current)
                n=len(children)-1
                if near:
                    q=sum(not c[1] for c in children)
                    assert n>0 or q==1
                    assert -8*n-6*q+F(3,2)*(4*n+2*q)==-2*n-3*q<0
                else:
                    assert n>=1
                    lam.extend(current)
                    assert -14*n+F(3,2)*6*n==-5*n<0
                offdiag+=len(S)**2-sum(len(c[0])**2 for c in children)
                for child in children:
                    visit(child,near)
            visit(tree)
            assert offdiag==k*(k-1)
            assert len(theta)==k-1 and len(lam)==k
            assert all(sum(a)==0 for a in theta)
            for vectors in (theta,lam):
                for i,a in enumerate(vectors):
                    assert sum(x*x for x in a)>0
                    for b in vectors[i+1:]:
                        assert sum(x*y for x,y in zip(a,b))==0
            count+=1
    print("orthogonal near/far tree checks:",count)

def sigma1(k):
    return sum(d for d in range(1,k+1) if k%d==0)

def sigma(k):
    return sum(F(1,d) for d in range(1,k+1) if k%d==0)

def jk_checks():
    N=30
    P=[[F(1)]]
    for k in range(1,N+1):
        poly=[F(0)]*(k+1)
        for j in range(1,k+1):
            for r,coef in enumerate(P[k-j]):
                poly[r+1]+=sigma1(j)*coef/k
        P.append(poly)
    partition=[1]+[0]*N
    for j in range(1,N+1):
        for k in range(j,N+1):
            partition[k]+=partition[k-j]
    # Independently form coefficients of exponential by convolutions.
    powers=[F(1)]+[F(0)]*N
    for r in range(1,N+1):
        powers=[sum(powers[k-j]*sigma(j) for j in range(1,k+1)) for k in range(N+1)]
        for k in range(r,N+1):
            assert P[k][r]==powers[k]/factorial(r)
    for k in range(1,N+1):
        assert P[k][1]==sigma(k)
        assert sum(P[k])==partition[k]
        assert all(c>0 for c in P[k][1:])
        NB=10*k*k+4*k-4
        NF=16*k*k+8*k-8
        assert -F(NB,4)+F(3*NF,8)-2*k*k-2*k+2==F(3*k*k,2)
    assert P[3][2]*(-9)+P[3][3]*81==0
    assert [F(partition[k])-sigma(k) for k in range(2,7)]==[F(1,2),F(5,3),F(13,4),F(29,5),F(9)]
    print("known JK polynomial and homogeneous measure checked through k =",N)

if __name__=="__main__":
    trace_checks()
    frame_checks()
    jk_checks()

