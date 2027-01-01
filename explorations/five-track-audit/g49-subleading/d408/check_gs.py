#!/usr/bin/env python3
"""Exact Grassmann check of the scoped local GS product-vertex polynomial."""
import numpy as np
lines=[(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]
def octmul(i,j):
    if i==0:return 1,j
    if j==0:return 1,i
    if i==j:return -1,0
    for a,b,c in lines:
        for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
            if (x,y)==(i,j):return 1,z
            if (y,x)==(i,j):return -1,z
    raise AssertionError()
def L(i):
    A=np.zeros((8,8),dtype=np.int64)
    for j in range(8):
        s,k=octmul(i,j); A[k,j]=s
    return A
G=[L(i) for i in (1,2,3,4,5,6,7,0)]
for i in range(8):
    for j in range(8):
        assert np.array_equal(G[i]@G[j].T+G[j]@G[i].T,2*np.eye(8,dtype=int)*(i==j))
G2=[[(G[i]@G[j].T-G[j]@G[i].T)//2 for j in range(8)] for i in range(8)]
def wedge(A,B):
    C={}
    for m,a in A.items():
        for n,b in B.items():
            if m&n:continue
            parity=sum((n&((1<<i)-1)).bit_count() for i in range(8) if m&(1<<i))%2
            C[m|n]=C.get(m|n,0)+(-1 if parity else 1)*a*b
    return {k:v for k,v in C.items() if v}
def add(A,B):
    C=A.copy()
    for k,v in B.items():C[k]=C.get(k,0)+v
    return {k:v for k,v in C.items() if v}
def K(i,k):
    M=sum((int(k[j])*G2[i][j] for j in range(8)))
    return {(1<<p)|(1<<q):2*int(M[p,q]) for p in range(8) for q in range(p+1,8) if M[p,q]}
def Q(k):
    A={}
    for i in range(8):
        B=K(i,k); A=add(A,wedge(B,B))
    return A
def d(k,p):return wedge(Q(k),Q(p)).get(255,0)
E=np.eye(8,dtype=int)
for k,p in [(E[7],E[7]),(E[7],E[0]),([1,2,3,0,1,0,-2,4],[2,-1,0,3,1,4,3,1]),(E[0],E[1])]:
    D=1152*int(np.dot(k,k))*int(np.dot(p,p))-9216*int(np.dot(k,p))**2
    assert d(k,p)==D;print(D)
def C(k,dot):
    T={}
    for i in range(8):
        P={1<<j:int(G[i][j,dot]) for j in range(8) if G[i][j,dot]}
        T=add(T,wedge(P,K(i,k)))
    return T
A,B=C(E[7],0),C(E[0],0)
assert sum(x*x for x in A.values())==252 and not A.keys()&B.keys()
print("D408 exact GS local algebra passes")
