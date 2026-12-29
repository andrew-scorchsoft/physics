"""Fermion gap. Even operator A = P_R (parity of a region R of 4 modes) commutes with EVERY even operator on R,
so single-site (or any) even commutators don't see it, yet it isn't local. Odd operators do see it."""
import numpy as np
n=4; Z=np.diag([1.,-1]); a=np.array([[0,1],[0,0.]]); I=np.eye(2)
def kr(l):
    M=np.eye(1)
    for x in l: M=np.kron(M,x)
    return M
c=[kr([Z]*i+[a]+[I]*(n-i-1)) for i in range(n)]; P=kr([Z]*n); com=lambda A,B:np.linalg.norm(A@B-B@A,2)
print("number ops",max(com(P,x.T@x) for x in c),"hops/pairs",max(max(com(P,x.T@y),com(P,x@y)) for x in c for y in c),"odd",min(com(P,x) for x in c))
