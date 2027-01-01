"""Exact polynomial coefficient certificate for flat coassociative and Cayley Hessian jets.
Joyce math/0406011 eqs.19,20; signs of Pontryagin use graph parameter orientation.
"""
import sympy as s
from itertools import permutations
from collections import defaultdict
J1=s.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
J2=s.Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
J=[J1,J2,J1*J2]
def add(*ps):
    z=defaultdict(int)
    for p in ps:
        for k,v in p.items():z[k]+=v
    return {k:v for k,v in z.items() if v}
def scale(p,n):return {k:n*v for k,v in p.items() if n*v}
def mul(p,q):
    z=defaultdict(int)
    for a,u in p.items():
        for b,v in q.items():z[tuple(sorted(a+b))]+=u*v
    return {k:v for k,v in z.items() if v}
def sq(p):return mul(p,p)
def trp(A,B):
    return add(*(mul(A[i][j],B[j][i]) for i in range(4) for j in range(4)))
def cert(n,coass):
    # Rational nullspace gives complete parametrization of the linear Hessian conditions.
    sy=[]; M=[]
    for a in range(n):
        K=s.zeros(4)
        for i in range(4):
            for j in range(i,4):
                v=s.Symbol('a%d%d%d'%(a,i,j));sy.append(v);K[i,j]=K[j,i]=v
        M.append(K)
    if coass:
        # Joyce (19): i df1 + j df2 - k df3. Sign of third normal irrelev. to contractions.
        E=sum((x*y for x,y in zip(J[:2]+[-J[2]],M)),s.zeros(4))
    else:
        E=s.Matrix(4,4,lambda b,j:sum(L[b,a]*M[a][i,j] for i,L in enumerate([s.eye(4)]+J) for a in range(4)))
    N=s.linear_eq_to_matrix(list(E),sy)[0].nullspace()
    assert len(N)==(15 if coass else 24)
    pol={z:{(r,):int(v[j]) for r,v in enumerate(N) if v[j]} for j,z in enumerate(sy)}
    for v in N:assert all(q.q==1 for q in v)
    A=[[[pol[K[i,j]] for j in range(4)] for i in range(4)] for K in M]
    for a in A:assert not add(*(a[i][i] for i in range(4)))
    S=[[add(*(mul(a[i][q],a[q][j]) for a in A for q in range(4))) for j in range(4)] for i in range(4)]
    G=add(*(sq(trp(a,b)) for a in A for b in A)); T=trp(S,S)
    C=scale(add(G,scale(T,-1)),4)
    assert C
    def R(i,j,k,l):return add(*(add(mul(a[i][k],a[j][l]),scale(mul(a[i][l],a[j][k]),-1)) for a in A))
    Rs=[[[[R(i,j,k,l) for l in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
    # P=4tr R∧R, sign includes antisymmetric matrix trace.
    P=add(*(scale(mul(Rs[i][j][k][l],Rs[u][v][k][l]),-ep)
       for perm in permutations(range(4)) for (i,j,u,v) in [perm]
       for ep in [(-1)**sum(perm[r]>perm[q] for r in range(4) for q in range(r+1,4))]
       for k in range(4) for l in range(4)))
    assert not add(C,scale(P,-1 if coass else 1))
    if coass:
        normR=add(*(sq(Rs[i][j][k][l]) for i in range(4) for j in range(4) for k in range(4) for l in range(4)))
        Euler=add(normR,scale(T,-4),sq(add(*(S[i][i] for i in range(4)))))
        assert not add(C,scale(Euler,-1))
    print('coassociative' if coass else 'Cayley','rank',len(N),'nonzero C monomials',len(C),'identities exact')
cert(3,True)
cert(4,False)
