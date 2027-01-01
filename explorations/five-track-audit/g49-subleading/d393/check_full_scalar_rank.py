"""Six- and eight-point finite-field component injectivity test. Exact rank witness.
Polynomial amplitudes are rational functions of spinors, so full rank mod prime certifies a rational full rank witness. This script only solves generic Ward linear space, not compact nonlocal amplitudes.
"""
import numpy as np
import random
from itertools import combinations, combinations_with_replacement, product
import check_scalar_rank_general as base
P=10007;base.P=P

# Exact integer elimination, upper-triangular pivot row basis.
def echelon(m):
    a=np.array(m,dtype=np.int64)%P; n,k=a.shape; r=0; piv=[]
    for j in range(k):
        s=next((i for i in range(r,n) if a[i,j]),None)
        if s is None:continue
        a[[r,s]]=a[[s,r]];a[r,j:]=a[r,j:]*pow(int(a[r,j]),-1,P)%P
        f=a[r+1:,j].copy(); a[r+1:,j:]=(a[r+1:,j:] - f[:,None]*a[r,j:][None,:])%P
        piv.append(j);r+=1
        if r==n:break
    return a[:r],piv

def nullem(m):
    a,piv=echelon(m); k=a.shape[1];free=[j for j in range(k) if j not in piv];N=np.zeros((k,len(free)),dtype=np.int64);N[free,np.arange(len(free))]=1
    for r,j in reversed(list(enumerate(piv))): N[j]=(-a[r,j+1:]@N[j+1:,:])%P
    assert not np.any(m@N%P)
    return N,free

# Build all coefficient vectors of wedge of row vectors in columns of W.
# W dims (number states, num rows to wedge, full Grassmann coordinate dimension)
def wedge_coeff(W,N):
    B=W.shape[0];cur=np.ones((B,1),dtype=np.int64); prev=[()];
    for a in range(W.shape[1]):
        xs=list(combinations(range(N),a+1)); index={s:i for i,s in enumerate(prev)}
        new=np.zeros((B,len(xs)),dtype=np.int64)
        for j in range(a+1):
            ids=np.array([index[x[:j]+x[j+1:]] for x in xs]);vs=np.array([x[j] for x in xs]);
            new+=(-1)**(a-j)*cur[:,ids]*W[:,a,vs]
        cur=new%P;prev=xs
    return cur,prev

def run(n,seed):
    rng=random.Random(seed);U=np.array([[rng.randrange(-8,9) for _ in range(n)] for _ in range(4)],dtype=np.int64);M=np.array([[rng.randrange(-8,9) for _ in range(n)] for _ in range(n)],dtype=np.int64);V=U@(M+M.T)
    L=np.empty((4,2*n),dtype=np.int64);L[:,::2]=U;L[:,1::2]=V;L=L%P
    assert not np.any((U@V.T-V@U.T)%P)
    _,piv=base.rref(L);N=[i for i in range(2*n) if i not in piv];T=np.zeros((2*n,len(N)),dtype=np.int64);T[N,np.arange(len(N))]=1;T[piv,:]=-base.inv(L[:,piv])@L[:,N]%P
    D=np.column_stack([(1 if j%2 else -1)*L[:,j^1] for j in N])%P
    K,free=base.null(D); k=n-4; dim=2*k; assert K.shape==(len(N),dim)
    omega=sum((np.outer(T[2*i],T[2*i+1])-np.outer(T[2*i+1],T[2*i])) for i in range(n))%P
    Om=omega[np.ix_(free,free)]
    assert not np.any((omega-K@Om@K.T)%P)
    masks=list(combinations(range(dim),k)); targets=list(combinations(range(dim),k+2)); ti={t:i for i,t in enumerate(targets)}
    W=np.zeros((len(targets),len(masks)),dtype=np.int64)
    for j,ms in enumerate(masks):
        for a,b in combinations(range(dim),2):
            if a in ms or b in ms:continue
            sgn=(-1)**sum(i>x for i in (a,b) for x in ms)
            W[ti[tuple(sorted((a,b)+ms))],j]=sgn*int(Om[a,b])%P
    Prim,_=null_em=base.null(W);d=Prim.shape[1]
    print('primitive dim',d,flush=True)
    R1=list(combinations(range(dim),k+1));r1i={t:i for i,t in enumerate(R1)}
    E=np.zeros((dim,len(R1),len(masks)),dtype=np.int64)
    for i in range(dim):
        for j,ms in enumerate(masks):
            if i in ms:continue
            E[i,r1i[tuple(sorted((i,)+ms))],j]=(-1)**sum(i>x for x in ms)
    EP=E@Prim%P; EPf=EP.astype(float)
    # Mixed R raising in the symplectic quotient.
    # Exact float products: summation only dim^2 terms of size (P-1)^3, <2^53.
    out=np.einsum('ij,iua,jvb->uvab',Om.astype(float),EPf,EPf,optimize=True)
    assert np.max(np.abs(out))<2**53 and np.all(out==np.rint(out))
    out=out.reshape(len(R1)**2,d,d).astype(np.int64)%P
    cols=list(combinations_with_replacement(range(d),2));ii=np.array([i for i,j in cols]);jj=np.array([j for i,j in cols]);off=(ii!=jj)
    R=(out[:,ii,jj]+out[:,jj,ii]*off[None,:])%P
    print('mixed R map',R.shape,flush=True)
    S,_=nullem(R); ss=S.shape[1];print('symmetric primitive pair dim',len(cols),'mixed R-null dim',ss,flush=True)
    # Build all masks in original eta coordinates and all primitive arm coefficients.
    forms=np.zeros((dim,2*n),dtype=np.int64);forms[:,N]=K.T
    ww=np.array([np.vstack((L,forms[list(ms),:])) for ms in masks],dtype=np.int64)
    co,fullm=wedge_coeff(ww,2*n);B=co.T@Prim%P
    lookup={sum(1<<j for j in t):i for i,t in enumerate(fullm)}
    # scalar states (blank,a b,c d,a d-b c, a b c d), R ordered layout.
    opt=[[(0,0,1)],[(3,0,1)],[(0,3,1)],[(1,2,1),(2,1,-1)],[(3,3,1)],
         [(1,1,1)],[(1,2,1),(2,1,1)],[(2,2,1)],
         [(1,0,1)],[(2,0,1)],[(0,1,1)],[(0,2,1)],
         [(3,1,1)],[(3,2,1)],[(1,3,1)],[(2,3,1)]]
    typ=[0,2,2,2,4,2,2,2,1,1,1,1,3,3,3,3]
    def scalarrow(states):
        a=[];b=[];sg=[]
        for ls in product(*(opt[k] for k in states)):
            am=bm=0;w=1;btotal=atotal=0
            for i,(x,y,z) in enumerate(ls):
                w*=z*(-1)**(btotal*x.bit_count());btotal+=y.bit_count();atotal+=x.bit_count()
                am|=x<<(2*i);bm|=y<<(2*i)
            if atotal!=n or btotal!=n:continue
            a.append(B[lookup[am]]);b.append(B[lookup[bm]]);sg.append(w)
        if not a:return np.zeros(len(cols),dtype=np.int64)
        a=np.array(a,dtype=np.int64);b=np.array(b,dtype=np.int64);sg=np.array(sg,dtype=np.int64)
        return np.sum(sg[:,None]*(a[:,ii]*b[:,jj]+a[:,jj]*b[:,ii]*off),axis=0)%P
    # deterministic random ordering, include all-scalar rows; rank certificate by actual pivots
    states=[a for a in product(range(5),repeat=n) if sum(typ[k] for k in a)==2*n and a.count(3)%2==0]
    rng.shuffle(states)
    pivot={};batch=[];nselected=0
    def process(batch):
        nonlocal nselected
        # exact float calculation since each dot product sum < 2^53.
        M1=np.array(batch,dtype=np.int64); v=(M1.astype(float)@S.astype(float)).astype(np.int64)%P
        for row in v:
            w=row.copy()
            # maintain pivot constraints, add one row.
            for j in sorted(pivot):
                t=w[j]
                if t: w[j:]=(w[j:]-t*pivot[j][j:])%P
            j=next((j for j,t in enumerate(w) if t),None)
            if j is not None:
                pivot[j]=w*pow(int(w[j]),-1,P)%P;nselected+=1
    for i,a in enumerate(states):
        batch.append(scalarrow(a))
        if len(batch)==64:
            process(batch);batch=[]
            if i%512==63:print('scalar sampled',i+1,'rank',len(pivot),'/',ss,flush=True)
            if len(pivot)==(105 if n==8 else ss):break
    if batch and len(pivot)<ss:process(batch)
    print('SCALAR n',n,'rank',len(pivot),'/',ss,'sampled',i+1,flush=True)
    if n==8:
        # Add sectors: one B and two fermions have soft grade 15; two B has grade 14.
        for kind,nt,nf in [('one-tensor',1,0),('two-fermion',0,2),('two-tensor',2,0),('one-tensor-two-fermion',1,2),('four-fermion',0,4),('three-tensor',3,0),('two-tensor-two-fermion',2,2),('one-tensor-four-fermion',1,4),('six-fermion',0,6)]:
            batch=[]
            for i in range(20000):
                a=[rng.randrange(5) for _ in range(n)]
                legs=rng.sample(range(n),nt+nf)
                for l in legs[:nt]:a[l]=rng.randrange(5,8)
                for l in legs[nt:]:a[l]=rng.randrange(8,16)
                if sum(typ[k] for k in a)!=2*n:continue
                batch.append(scalarrow(a))
                if len(batch)==64:
                    process(batch);batch=[]
                    if len(pivot)==ss:break
            if batch and len(pivot)<ss:process(batch)
            print(kind,'rank',len(pivot),'/',ss,'attempts',i+1,flush=True)
            if len(pivot)==ss:break
    print('FINAL n',n,'rank',len(pivot),'/',ss,flush=True)
    return len(pivot),ss

if __name__=='__main__':
    import sys
    for n in ([int(sys.argv[1])] if len(sys.argv)>1 else [6,8]):
        rank,ss=run(n,4420); assert rank==ss=={6:14,8:594}[n]
