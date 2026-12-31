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
        v=prod(d4,x);data.append((v,pow(int(w),-1,p)))
    T=sum((c*np.outer(vec(v,6),vec(v,6)) for v,c in data),np.zeros((len(C[6]),len(C[6])),np.int64))%p
    assert np.any(T)
    lb=L.copy();lb[:,::2]=-L[:,1::2];lb[:,1::2]=L[:,::2]
    for A in range(4):
        tensor=np.zeros((len(C[5]),len(C[6])),np.int64)
        for f,c in data:
            g={}
            for j in range(12):g=add(g,D(f,j),int(lb[A,j]))
            tensor=(tensor+c*np.outer(vec(g,5),vec(f,6)))%p
        print('seed',seed,'Qbar',A,np.count_nonzero(tensor))
    omega={3<<(2*i):1 for i in range(6)}
    R=sum((c*np.outer(vec(prod(omega,v),8),vec(v,6)) for v,c in data),np.zeros((len(C[8]),len(C[6])),np.int64))%p
    print('Rplus11 nonzero',np.count_nonzero(R))
for seed in range(2):test(seed+5)
