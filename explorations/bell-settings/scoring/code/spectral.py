import numpy as np, itertools
def sym(a,b,n):
    ax,az=a>>n,a&((1<<n)-1);bx,bz=b>>n,b&((1<<n)-1)
    return (bin(ax&bz).count('1')+bin(az&bx).count('1'))&1
def span(vs):
    S={0}
    for v in vs: S|={s^v for s in S}
    return frozenset(S)
def lagrangians(n):
    N=1<<(2*n);res=set()
    def rec(S,basis):
        if len(basis)==n: res.add(S);return
        for v in range(1,N):
            if v in S: continue
            if all(sym(v,b,n)==0 for b in basis):
                if basis and v<max(basis): continue
                rec(span(basis+[v]),basis+[v])
    rec(frozenset({0}),[])
    return list(res)
for n in [2,4]:
    L=lagrangians(n);print(n,"lagrangians",len(L))
    m=n//2
    P=1  # a Z-type vector, any nonzero works by symmetry
    LP=[x for x in L if P in x];k=len(LP);print("containing P",k)
    A=np.zeros((k,k))
    for i,x in enumerate(LP):
        for j,y in enumerate(LP):
            if len(x&y)==2**m: A[i,j]=1
    deg=A.sum(1);print("degrees",set(deg))
    s=np.linalg.svd(A/deg[:,None],compute_uv=False);print("top singular values",np.round(s[:4],6),"2^-m",2**-m)
    # unconditioned graph
    k2=len(L);A2=np.zeros((k2,k2))
    for i,x in enumerate(L):
        for j,y in enumerate(L):
            if len(x&y)==2**m: A2[i,j]=1
    d2=A2.sum(1);ev=np.sort(np.abs(np.linalg.eigvalsh(A2/d2[0])))[::-1];print("unconditioned",np.round(ev[:4],6))
