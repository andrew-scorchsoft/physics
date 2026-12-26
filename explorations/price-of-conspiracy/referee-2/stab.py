"""Independent enumeration of stabiliser bases. Pauli = (x,z) bits packed as x|z<<n, Hermitian operator i^{x.z} X^x Z^z."""
import numpy as np, itertools
def pc(a): return bin(a).count('1')
def symp(p,q,n):
    m=(1<<n)-1
    return (pc((p&m)&(q>>n))+pc((p>>n)&(q&m)))&1
_I=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[1,0],[0,-1]]),np.array([[0,-1j],[1j,0]])]
def mat(p,n):
    M=np.eye(1,dtype=complex)
    for i in range(n): M=np.kron(M,_I[((p>>i)&1)|(((p>>(n+i))&1)<<1)])
    return M
def sgnprod(p,q,n):
    """for commuting p,q: W_p W_q = sgn * W_{p^q}; sgn from single-qubit phase table"""
    k=0
    tab={(1,2):-1,(2,1):1,(1,3):1,(3,1):-1,(2,3):-1,(3,2):1} # XZ=-iY, ZX=iY, XY=iZ, YX=-iZ, ZY=-iX, YZ=iX
    for i in range(n):
        a=((p>>i)&1)|(((p>>(n+i))&1)<<1); b=((q>>i)&1)|(((q>>(n+i))&1)<<1)
        k+=tab.get((a,b),0)
    k%=4; assert k in(0,2); return 1 if k==0 else -1
def isotropic(n,m):
    """all m-dim isotropic subspaces, as frozensets"""
    cur={frozenset([0])}
    for _ in range(m):
        nx=set()
        for S in cur:
            seen=set(S)
            for p in range(1,4**n):
                if p in seen or any(symp(p,q,n) for q in S): continue
                T=[p^q for q in S]; seen.update(T); nx.add(S|frozenset(T))
        cur=nx
    return sorted(cur,key=sorted)
def gens(S):
    g=[];sp={0}
    for p in sorted(S):
        if p not in sp: g.append(p); sp|={p^q for q in sp}
    return g
def characters(S,n):
    """dict list: every consistent sign assignment P->s(P) on the Hermitian representatives W_P, P in S"""
    g=gens(S); out=[]
    for bits in itertools.product([1,-1],repeat=len(g)):
        s={0:1}
        for p,b in zip(g,bits):
            s.update({p^q: b*v*sgnprod(p,q,n) for q,v in list(s.items())})
        out.append(s)
    return out
def proj(s,n):
    d=2**n; return sum(v*mat(p,n) for p,v in s.items())/len(s)
