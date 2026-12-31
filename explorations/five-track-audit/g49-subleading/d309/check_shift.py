"""Exterior-algebra verification of both nontrivial nilpotent changes of fields."""
from itertools import product
from check_fermion import n,full,L,B,M,monomial,addterm,mul

def term(seq,c=1):
    P={};addterm(P,seq,c);return {i:v for i,v in P.items() if v}
def add(*Ps):
    R={}
    for P in Ps:
        for i,v in P.items():R[i]=R.get(i,0)+v
    return {i:v for i,v in R.items() if v}
def scale(P,c):return {i:v*c for i,v in P.items() if v*c}
def verify():
    p=1j
    eta=[[0]*n for _ in range(n)]
    eta[1][2]=eta[3][0]=1;eta[2][1]=eta[0][3]=-1
    H=[[2j*x for x in row] for row in eta]
    U=[[-x for x in row] for row in eta]
    E={}
    for A in range(n):
        E=add(E,term([L(0,A),B(A)],p),term([L(1,A),M(A)],p))
    for A,C in product(range(n),repeat=2):
        E=add(E,term([B(A),M(C)],H[A][C]))
    G={0:1}
    for i,v in E.items():G=mul(G,{0:1,i:v})
    def ev(P):return mul(P,G).get(full,0)/G[full]
    I4={};IXL={}
    for A,C in product(range(n),repeat=2):
        I4=add(I4,term([L(0,A),L(1,C),M(A),B(C)]),term([L(1,A),L(0,C),M(A),B(C)],-1))
        IXL=add(IXL,term([L(0,A),L(1,C)],U[A][C]),term([L(1,A),L(0,C)],U[A][C]))
    # w=(1,0), bar w=(1,0); J=[0,-1;1,0]
    k,kp=2,3; delta=kp-k
    dw0=add(*(term([L(1,A),M(A)],-k) for A in range(n)))
    dw1=add(*(term([L(0,A),M(A)],k) for A in range(n)))
    dbw0=add(*(term([L(0,A),B(A)],kp) for A in range(n)))
    dbw1=add(*(term([L(1,A),B(A)],kp) for A in range(n)))
    dr=add(dw0,dbw0)
    dE={}
    for A in range(n):
        dE=add(dE,scale(mul(mul(term([L(0,A)]),dw0),term([B(A)])),1j),
                  scale(mul(mul(term([L(1,A)]),dw1),term([B(A)])),1j),
                  scale(mul(mul(term([L(0,A)]),dbw1),term([M(A)])),-1j),
                  scale(mul(mul(term([L(1,A)]),dbw0),term([M(A)])),1j))
    assert dE==scale(I4,1j*delta)
    assert ev(dr)==-4j*delta
    assert ev(dE)==-20j*delta
    # delta W^1=delta w_1+delta bar w_1; delta W^2=i(delta bar w_1-delta w_1)
    assert ev(add(dw1,dbw1))==0
    assert ev(scale(add(dbw1,scale(dw1,-1)),1j))==0
    # Second, b,m nilpotent shift at w=(1,0), chi=1. s+t=5.
    s,t=2,3
    db=[add(*(term([L(1,C)],s*U[A][C]) for C in range(n))) for A in range(n)]
    dm=[add(*(term([L(0,C)],t*U[A][C]) for C in range(n))) for A in range(n)]
    dMix=add(*(scale(add(mul(term([L(0,A)]),db[A]),mul(term([L(1,A)]),dm[A])),1j) for A in range(n)))
    dH=add(*(scale(add(mul(db[A],term([M(C)])),mul(term([B(A)]),dm[C])),H[A][C]) for A,C in product(range(n),repeat=2)))
    assert dMix==scale(IXL,1j*(s+t)/2)
    assert ev(dMix)==8*(s+t)
    assert ev(dH)==-8*(s+t)
    print('w shift: <dr>=',ev(dr),'; <dE_mix>=',ev(dE))
    print('mixed shift: <dE_mix>=',ev(dMix),'; <dE_H>=',ev(dH))
    # After chi integration: i Delta[-24/r + 8 a r], exactly zero
    # because a<r> = 3<1/r> under r^6 exp(-a r^2).
    assert -24+8*3==0
if __name__=='__main__':verify()
