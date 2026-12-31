"""Exact Gaussian-integer check of three explicit k=1 Berezin contractions."""
from itertools import product
n=4
full=(1<<16)-1
L=lambda f,A:f*4+A
B=lambda A:8+A
M=lambda A:12+A
def monomial(seq,z=1):
    s=0
    for i in seq:
        if s>>i&1:return 0,0
        z*=(-1)**((s>>(i+1)).bit_count())
        s|=1<<i
    return s,z
def addterm(D,seq,z=1):
    s,z=monomial(seq,z)
    D[s]=D.get(s,0)+z
def mul(P,Q):
    R={}
    for x,a in P.items():
        for y,b in Q.items():
            if x&y:continue
            s=sum((x>>(i+1)).bit_count() for i in range(16) if y>>i&1)
            R[x|y]=R.get(x|y,0)+a*b*(-1)**s
    return {x:a for x,a in R.items() if a}
def verify():
    # r=1, chi only a=1; eta^1 and barSigma=-eta^1 (SWY A.6-7)
    eta=[[0 for _ in range(n)] for _ in range(n)]
    eta[1][2]=eta[3][0]=1
    eta[2][1]=eta[0][3]=-1
    p=1j
    terms=[]
    for A in range(n):
        terms.extend([([L(0,A),B(A)],p),([L(1,A),M(A)],p)])
    for A,C in product(range(n),repeat=2):
        if eta[A][C]:terms.append(([B(A),M(C)],2j*eta[A][C]))
    Z={0:1}
    for inds,c in terms:
        T={0:1};addterm(T,inds,c);Z=mul(Z,T)
    def expect(P):return mul(P,Z).get(full,0)/Z[full]
    I4={};IXL={};mix={}
    for A,C in product(range(n),repeat=2):
        addterm(I4,[L(0,A),L(1,C),M(A),B(C)])
        addterm(I4,[L(1,A),L(0,C),M(A),B(C)],-1)
        if eta[A][C]:
            addterm(IXL,[L(0,A),L(1,C)],-eta[A][C])
            addterm(IXL,[L(1,A),L(0,C)],-eta[A][C])
    for A in range(n):
        addterm(mix,[L(0,A),B(A)],p)
        addterm(mix,[L(1,A),M(A)],p)
    assert Z[full]==1
    assert expect(I4)==-20
    assert expect(IXL)==-16j
    assert expect(mix)==8
    print("Four-R, WXLL, mixing checks:",expect(I4),expect(IXL),expect(mix))
if __name__=="__main__":verify()
