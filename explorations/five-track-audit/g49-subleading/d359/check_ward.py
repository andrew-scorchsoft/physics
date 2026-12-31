import numpy as np,itertools,random
p=1009
N=12
C={d:[sum(1<<a for a in m) for m in itertools.combinations(range(N),d)] for d in range(13)}
ix={d:{m:j for j,m in enumerate(C[d])} for d in C}
def sign(a,b): return -1 if sum((b&((1<<i)-1)).bit_count() for i in range(N) if (a>>i)&1)%2 else 1
def prod(f,g):
    h={}
    for a,x in f.items():
        for b,y in g.items():
            if a&b:continue
            c=a|b;h[c]=(h.get(c,0)+sign(a,b)*x*y)%p
    return {k:v for k,v in h.items() if v}
def add(f,g,c=1):
    h=dict(f)
    for a,x in g.items():h[a]=(h.get(a,0)+c*x)%p
    return {k:v for k,v in h.items() if v}
def D(f,j):
    return {m^(1<<j):((-1)**((m&((1<<j)-1)).bit_count())*a)%p for m,a in f.items() if (m>>j)&1}
def pf(P):return (P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])%p
def dual(P):
    return np.array([[0,P[2,3],-P[1,3],P[1,2]],[-P[2,3],0,P[0,3],-P[0,2]],[P[1,3],-P[0,3],0,P[0,1]],[-P[1,2],P[0,2],-P[0,1],0]])%p
def mom(L):return (np.outer(L[:,0],L[:,1])-np.outer(L[:,1],L[:,0]))%p
def decomp(P):
    PP=P.copy();out=[]
    while np.any(PP):
        i,j=next((i,j) for i in range(4) for j in range(i+1,4) if PP[i,j]);a=PP[:,j];b=PP[i,:]*pow(int(PP[i,j]),-1,p)%p; L=np.column_stack((a,b))%p;PP=(PP-mom(L))%p;out.append(L)
    assert len(out)==2
    return out

def vec(f,d):return np.array([f.get(m,0) for m in C[d]],np.int64)
def form(L,i):return [{1<<j:int(L[A,j]) for j in i if L[A,j]} for A in range(4)]
def delta(Q):
    v={0:1}
    for q in Q:v=prod(v,q)
    return v

def X(A,L,P):
    QA=form(L,[2*i+a for i in A for a in range(2)]);PS=sum((P[i] for i in A),np.zeros((4,4),dtype=np.int64))%p;H=dual(PS);x={}
    for a in range(4):
        for b in range(a+1,4):x=add(x,prod(QA[a],QA[b]),int(H[a,b]))
    return x,pf(PS)

def test(seed):
    rng=np.random.default_rng(seed)
    P0=[rng.integers(0,p,(4,2)) for _ in range(4)];P0+=decomp(-sum(map(mom,P0))%p);P=list(map(mom,P0)); assert not np.any(sum(P)%p)
    L=np.hstack(P0);Q=form(L,range(12));d4=delta(Q);data=[]
    for A in itertools.combinations(range(6),3):
        if 0 not in A:continue
        x,w=X(A,L,P)
        if not w:return
        v=prod(d4,x);data.append((v,v,pow(int(w),-1,p)))
    Cdata=[]
    for i in range(6):
        for j in range(6):
            if i!=j:
                f=prod(d4,{3<<(2*i):1});g=prod(d4,{3<<(2*j):1});w=pf((P[i]+P[j])%p)
                Cdata.append((f,g,int(w)))
    lb=L.copy();lb[:,::2]=-L[:,1::2];lb[:,1::2]=L[:,::2]
    def dward(f,A):
        g={}
        for j in range(12):g=add(g,D(f,j),int(lb[A,j]))
        return g
    def combine(td,fd,gd,transf,transg):
        T=np.zeros((len(C[fd]),len(C[gd])),np.int64)
        for f,g,c in td:T=(T+c*np.outer(vec(transf(f),fd),vec(transg(g),gd)))%p
        return T
    ident=lambda x:x
    t0=combine(data,5,6,lambda f:dward(f,0),ident);t1=combine(Cdata,5,6,lambda f:dward(f,0),ident)
    v=tuple(np.argwhere(t1!=0)[0]);ratio=(-int(t0[v])*pow(int(t1[v]),-1,p))%p
    # determine coefficient from one Ward entry, check all other entries independently.
    print('seed',seed,'ratio',ratio, '−1',p-1, '−1/4',pow(4,-1,p)*-1%p)
    td=data+[(f,g,c*ratio%p) for f,g,c in Cdata]
    for A in range(4):
        for sign in [1,2]:
            T=combine(td,5,6,lambda f:dward(f,A),ident) if sign==1 else combine(td,6,5,ident,lambda f:dward(f,A))
            assert not np.any(T), ('Qbar',A,sign,np.count_nonzero(T))
    omega={3<<(2*i):1 for i in range(6)}
    for I in [1,2]:
        R=combine(td,8,6,lambda f:prod(omega,f),ident) if I==1 else combine(td,6,8,ident,lambda f:prod(omega,f))
        assert not np.any(R), ('Rplus',I,np.count_nonzero(R))
    def rlower(f):
        g={}
        for i in range(6):g=add(g,D(D(f,2*i),2*i+1))
        return g
    for I in [1,2]:
        R=combine(td,4,6,rlower,ident) if I==1 else combine(td,6,4,ident,rlower)
        assert not np.any(R), ('Rminus',I,np.count_nonzero(R))
    # Cross raising R^12 ~ sum eta_i,+^1 eta_i,-^2 - eta_i,-^1 eta_i,+^2.
    R=np.zeros((len(C[7]),len(C[7])),np.int64)
    for j in range(6):
        e0={1<<(2*j):1};e1={1<<(2*j+1):1}
        R=(R+combine(td,7,7,lambda f:prod(e0,f),lambda g:prod(e1,g))-combine(td,7,7,lambda f:prod(e1,f),lambda g:prod(e0,g)))%p
    assert not np.any(R), ('crossR+',np.count_nonzero(R))
    R=np.zeros((len(C[5]),len(C[5])),np.int64)
    for j in range(6):R=(R+combine(td,5,5,lambda f:D(f,2*j),lambda g:D(g,2*j+1))-combine(td,5,5,lambda f:D(f,2*j+1),lambda g:D(g,2*j)))%p
    assert not np.any(R), ('crossR-',np.count_nonzero(R))
    print('all 8 Qbar, 3 Rraising, 3 Rlowering passed')
for seed in range(2):test(seed+5)
