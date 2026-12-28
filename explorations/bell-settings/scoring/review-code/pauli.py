import numpy as np, itertools
from functools import lru_cache
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); Y=np.array([[0,-1j],[1j,0]])
def xz(v,n): return [(v>>i)&1 for i in range(n)],[(v>>(n+i))&1 for i in range(n)]
def sym(u,v,n):
    xu,zu=xz(u,n); xv,zv=xz(v,n)
    return (sum(a*b for a,b in zip(xu,zv))+sum(a*b for a,b in zip(zu,xv)))%2
def pmat(v,n):
    x,z=xz(v,n); M=np.array([[1]])
    for i in range(n):
        if x[i] and z[i]: m=Y
        elif x[i]: m=X
        elif z[i]: m=Z
        else: m=I2
        M=np.kron(M,m)   # qubit 0 is most significant
    return M
def span(gens):
    s={0}
    for g in gens: s|={a^g for a in s}
    return frozenset(s)
def lagrangians(n):
    N=4**n; res=set()
    def rec(gens,sp):
        if len(gens)==n: res.add(sp); return
        for v in range(max(gens) + 1 if gens else 1, N):
            if v in sp: continue
            if all(sym(v,g,n)==0 for g in gens):
                rec(gens+[v],span(gens+[v]))
    # cheaper: reduced approach for small n
    rec([],frozenset({0}))
    return sorted(res,key=lambda s:sorted(s))
def basis_of(sp):
    gens=[]; cur={0}
    for v in sorted(sp):
        if v not in cur: gens.append(v); cur={a^v for a in cur}|cur
    return gens
def eigenstates(sp,n):
    gens=basis_of(sp); d=2**n; out=[]
    for signs in itertools.product([1,-1],repeat=n):
        Pj=np.eye(d,dtype=complex)
        for g,s in zip(gens,signs): Pj=Pj@(np.eye(d)+s*pmat(g,n))/2
        w,V=np.linalg.eigh(Pj); out.append(V[:,-1])
    return out
