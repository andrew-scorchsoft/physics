import numpy as np, itertools
I2=np.eye(2);X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);Y=1j*X@Z
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j])
def kron(*a):
    r=np.array([[1]])
    for x in a: r=np.kron(r,x)
    return r
def op1(g,i,n): return kron(*[g if j==i else I2 for j in range(n)])
def cnot(c,t,n):
    d=2**n;M=np.zeros((d,d))
    for k in range(d):
        bits=[(k>>(n-1-j))&1 for j in range(n)]
        if bits[c]: bits[t]^=1
        k2=sum(b<<(n-1-j) for j,b in enumerate(bits));M[k2,k]=1
    return M
def canon(v):
    i=np.argmax(np.abs(v)>1e-9);v=v*np.conj(v[i])/abs(v[i]);return tuple(np.round(v,6))
def states(n):
    gens=[op1(H,i,n) for i in range(n)]+[op1(S,i,n) for i in range(n)]+[cnot(a,b,n) for a in range(n) for b in range(n) if a!=b]
    v0=np.zeros(2**n,complex);v0[0]=1
    seen={canon(v0):v0};frontier=[v0]
    while frontier:
        nf=[]
        for v in frontier:
            for g in gens:
                w=g@v;c=canon(w)
                if c not in seen: seen[c]=w;nf.append(w)
        frontier=nf
    return list(seen.values())
def paulis(n):
    P=[];lab=[]
    for t in itertools.product(range(4),repeat=n):
        P.append(kron(*[[I2,X,Y,Z][k] for k in t]));lab.append(t)
    return P,lab
def table(n):
    st=states(n);P,lab=paulis(n)
    T=np.array([[np.real(np.conj(s)@p@s) for p in P] for s in st])
    return np.round(T).astype(int),lab
if __name__=="__main__":
    for n in [1,2,3]:
        T,lab=table(n);print(n,T.shape,set(T.flatten()))
        np.save(f"T{n}.npy",T)
