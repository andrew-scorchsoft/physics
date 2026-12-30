"""Pointwise test, in the aligned bosonic frame. Gaussian integer Pfaffians modulo 1009.
Uses no inverse of the full matrix. Entries are those of sqrt(2) M.
"""
from pathlib import Path
exec(Path(__file__).with_name('rank.py').read_text().split('exec(src[src.index')[0])
def pf(A):
    A=A.copy()%p
    z=1
    for k in range(0,72,2):
        js=np.flatnonzero(A[k,k+1:])
        if not len(js):return 0
        l=k+1+js[0]
        if l!=k+1:
            z=-z
            A[[k+1,l]]=A[[l,k+1]]
            A[:,[k+1,l]]=A[:,[l,k+1]]
        b=int(A[k,k+1])
        z=z*b%p
        x,y=A[k:k+2,k+2:]
        A[k+2:,k+2:]=(A[k+2:,k+2:]-(np.outer(x,y)-np.outer(y,x))*pow(b,-1,p))%p
    return z
def det(A):
    A=A.copy()%p
    z=1
    for k in range(72):
        js=np.flatnonzero(A[k:,k])
        if not len(js):return 0
        l=k+js[0]
        if l!=k:
            z=-z
            A[[k,l]]=A[[l,k]]
        b=int(A[k,k])
        z=z*b%p
        A[k+1:]=(A[k+1:]-A[k+1:,k,None]*A[k]*pow(b,-1,p))%p
    return z
# Deterministic small integer points. Only the a block is changed.
x=np.array([((j**3+j*j+2*j+1)%7)-3 for j in range(44)])
x[12:36]=[(j*j+1)%11-5 for j in range(24)]
print('first vector',x.tolist())
R=[]
for k in [1,2]:
    y=x.copy();y[:12]*=k
    vals=[]
    for ll,q in [(1,1),(-1,ii),(1,-ii),(1,-1)]:
        M=np.einsum('m,mab->ab',y,mat(q,ll))
        v=pf(M)
        assert v*v%p==det(M)
        vals.append(v)
    print('a multiplier',k,'Pf mod p, sampler, literal, alternative, negative chirality',vals)
    R.append([v*pow(vals[0],-1,p)%p for v in vals])
print('ratios',R)
assert all(R[0][i]!=R[1][i] for i in [1,2,3])
