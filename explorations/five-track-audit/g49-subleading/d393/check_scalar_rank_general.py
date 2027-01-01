import numpy as np
from itertools import combinations
import random
P=1000003

def rref(m):
    m=np.array(m,dtype=np.int64)%P
    n,k=m.shape; j=0; piv=[]
    for i in range(k):
        s=next((a for a in range(j,n) if m[a,i]),None)
        if s is None:continue
        m[[j,s]]=m[[s,j]];m[j]=m[j]*pow(int(m[j,i]),-1,P)%P
        f=m[:,i].copy();f[j]=0
        m=(m-f[:,None]*m[j][None,:])%P
        piv.append(i);j+=1
        if j==n:break
    return m,piv

def null(m):
    a,piv=rref(m); free=[i for i in range(a.shape[1]) if i not in piv]; b=np.zeros((a.shape[1],len(free)),dtype=np.int64)
    b[free,np.arange(len(free))]=1
    for j,i in enumerate(piv):b[i]=-a[j,free]%P
    assert not np.any(m@b%P)
    return b,free

def inv(m):
    a,p=rref(np.column_stack((m,np.eye(len(m),dtype=np.int64))));assert p==list(range(len(m)));return a[:,len(m):]

def det(m):
    a=np.array(m,dtype=np.int64)%P
    d=1
    for j in range(len(a)):
        s=next((i for i in range(j,len(a)) if a[i,j]),None)
        if s is None:return 0
        if s!=j:a[[j,s]]=a[[s,j]];d=-d
        x=int(a[j,j]);d=(d*x)%P;a[j]=(a[j]*pow(x,-1,P))%P
        if j+1<len(a):a[j+1:]=(a[j+1:]-a[j+1:,j,None]*a[j])%P
    return d%P

def rank(m):return len(rref(m)[1])

def witness(n,seed):
    rng=random.Random(seed);U=np.array([[rng.randrange(-8,9) for _ in range(n)] for _ in range(4)],dtype=np.int64);M=np.array([[rng.randrange(-8,9) for _ in range(n)] for _ in range(n)],dtype=np.int64);V=U@(M+M.T)
    L=np.empty((4,2*n),dtype=np.int64);L[:,::2]=U;L[:,1::2]=V;L=L%P
    assert not np.any((U@V.T-V@U.T)%P)
    _,piv=rref(L);N=[i for i in range(2*n) if i not in piv];T=np.zeros((2*n,len(N)),dtype=np.int64);T[N,np.arange(len(N))]=1;T[piv,:]=-inv(L[:,piv])@L[:,N]%P
    # quotient derivative, after extracting four delta multiplication forms
    D=np.column_stack([(1 if j%2 else -1)*L[:,j^1] for j in N])%P
    K,free=null(D); k=n-4; dim=2*k; assert K.shape==(len(N),dim)
    # symplectic raising form on quotient, express in K via free rows
    omega=sum((np.outer(T[2*i],T[2*i+1])-np.outer(T[2*i+1],T[2*i])) for i in range(n))%P
    Om=omega[np.ix_(free,free)]
    assert not np.any((omega-K@Om@K.T)%P), 'R form does not lie in invariant K'
    assert rank(Om)==dim
    masks=list(combinations(range(dim),k)); targets=list(combinations(range(dim),k+2)); tindex={t:i for i,t in enumerate(targets)}
    W=np.zeros((len(targets),len(masks)),dtype=np.int64)
    for j,ms in enumerate(masks):
        for a,b in combinations(range(dim),2):
            if a in ms or b in ms:continue
            sgn=(-1)**sum(i>x for i in (a,b) for x in ms)
            W[tindex[tuple(sorted((a,b)+ms))],j]=sgn*int(Om[a,b])%P
    Prim,_=null(W)
    # determinant wedge coefficients for states with each selected leg pair fully occupied
    forms=np.zeros((dim,2*n),dtype=np.int64); forms[:,N]=K.T
    legsub=list(combinations(range(n),n//2)); B=np.zeros((len(legsub),len(masks)),dtype=np.int64)
    for j,ms in enumerate(masks):
        A=np.row_stack((L,forms[list(ms),:]))
        for i,legs in enumerate(legsub):
            cols=[x for l in legs for x in (2*l,2*l+1)]
            B[i,j]=det(A[:,cols])
    rB=rank(B); rp=rank(B@Prim%P)
    print('n',n,'seed',seed,'all arm dim',len(masks),'primitive',Prim.shape[1], 'pair projection rank',rB,'primitive projection rank',rp,flush=True)
    return rp,Prim.shape[1]

if __name__=='__main__':
    for n in (6,8):
        witness(n,4420)
