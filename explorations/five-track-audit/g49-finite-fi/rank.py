"""Exact elimination over F_1009[i]/(i-469) to test constant L Fierz + polynomial R.
Sampler-normalised mass ratio q, optionally a relative sign on lambda-lambda.
"""
from pathlib import Path
from collections import defaultdict
import numpy as np
src=Path(Path(__file__).resolve().parents[0] / 'ward/full_vector_certificate.py').read_text()
exec(src.split('# Basis 0')[0])
p=1009
ii=next(n for n in range(p) if n*n%p==p-1)
print('p and i',p,ii)
def mat(q,ll):
    M=np.zeros((44,72,72),dtype='int64')
    for m,mm in enumerate(Ms):
        for a,b,c in mm:
            if a>=b: continue
            n=int(c.x)+ii*int(c.y)
            if a>=56:n*=q
            if 24<=a<b<56:n*=ll
            M[m,a,b]=n%p;M[m,b,a]=-n%p
    return M
def null(M):
    rows=defaultdict(dict)
    for m,b,c in zip(*np.where(np.triu(M)!=0)):
        for a in range(72):
            if a!=b and a!=c:
                rows[tuple(sorted((a,b,c)))][72*int(m)+a]=int(M[m,b,c])*(-1 if b<a<c else 1)%p
    piv={}
    for r in sorted(rows.values(),key=len):
        while r:
            k=min(r);v=r[k]
            if k not in piv:
                h=pow(v,-1,p);piv[k]={a:b*h%p for a,b in r.items()}
                break
            for a,b in piv[k].items():
                w=(r.get(a,0)-v*b)%p
                if w:r[a]=w
                else:r.pop(a,None)
    free=sorted(set(range(3168))-set(piv))
    N=np.zeros((3168,len(free)),dtype=np.int64)
    N[free]=np.eye(len(free),dtype=int)
    for k in sorted(piv,reverse=True):
        N[k]=-sum(v*N[a] for a,v in piv[k].items() if a!=k)%p
    print('exterior rows',len(rows),'rank',len(piv),'nullity',len(free),flush=True)
    return N.reshape(44,72,-1)
exec(src[src.index('# Compute Q-int'):src.index('# Certificate supplied')])
def rankreduce(A,cols):
    A=A.copy()%p
    k=0
    for j in range(cols):
        pivots=np.nonzero(A[k:,j])[0]
        if not len(pivots): continue
        l=k+pivots[0]
        A[[k,l]]=A[[l,k]]
        row=A[k]*pow(int(A[k,j]),-1,p)%p
        A=(A-A[:,j,None]*row)%p
        A[k]=row
        k+=1
    return k,A
def test(M,N):
    rng=np.random.default_rng(314159)
    u,v=rng.integers(-3,4,(2,44))
    values=[]
    for t in range(4):
        x=u+t*v
        g=np.array([sum(c*int(np.prod(x[list(k)])) for k,c in r.items() if max(k)<44)%p for r in dG[:44]],dtype='int64')
        A=np.tensordot(x,M,axes=1)
        rhs=np.tensordot(g,N,axes=1)
        rank,R=rankreduce(np.column_stack((A,rhs)),72)
        assert rank==72
        values.append(R[:,72:])
        assert np.array_equal(A @ R[:,72:] %p,rhs%p)
    # Every solution at h=0 is homogeneous quadratic since M is generically invertible.
    D=values[3]-3*values[2]+3*values[1]-values[0]
    k,_=rankreduce(D,D.shape[1])
    print('rank of third difference restricted to exterior kernel',k,'remaining dimension <=',D.shape[1]-k)
    return D.shape[1]-k
for q,ll in [(1,1),(ii,1),(-ii,1),(ii,-1),(-ii,-1),(-1,1),(1,-1),(-1,-1)]:
    print('q,ll',q,ll)
    M=mat(q,ll); N=null(M)
    assert test(M,N)==(8 if (q,ll)==(1,1) else 0)
