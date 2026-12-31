import numpy as np,itertools,random,math
p=0
N=12
C={d:[sum(1<<a for a in m) for m in itertools.combinations(range(N),d)] for d in range(13)}
ix={d:{m:j for j,m in enumerate(C[d])} for d in C}
def sign(a,b): return -1 if sum((b&((1<<i)-1)).bit_count() for i in range(N) if (a>>i)&1)%2 else 1
def prod(f,g):
    h={}
    for a,x in f.items():
        for b,y in g.items():
            if a&b:continue
            c=a|b;h[c]=(h.get(c,0)+sign(a,b)*x*y)
    return {k:v for k,v in h.items() if v}
def add(f,g,c=1):
    h=dict(f)
    for a,x in g.items():h[a]=(h.get(a,0)+c*x)
    return {k:v for k,v in h.items() if v}
def D(f,j):
    return {m^(1<<j):((-1)**((m&((1<<j)-1)).bit_count())*a) for m,a in f.items() if (m>>j)&1}
def pf(P):return (P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])
def dual(P):
    return np.array([[0,P[2,3],-P[1,3],P[1,2]],[-P[2,3],0,P[0,3],-P[0,2]],[P[1,3],-P[0,3],0,P[0,1]],[-P[1,2],P[0,2],-P[0,1],0]])
def mom(L):return (np.outer(L[:,0],L[:,1])-np.outer(L[:,1],L[:,0]))
def decomp(P):
    PP=P.copy();out=[]
    while np.any(PP):
        i,j=next((i,j) for i in range(4) for j in range(i+1,4) if abs(PP[i,j])==1);a=PP[:,j];b=PP[i,:]*int(PP[i,j]); L=np.column_stack((a,b));PP=(PP-mom(L));out.append(L)
    assert len(out)==2
    return out

def vec(f,d):return np.array([f.get(m,0) for m in C[d]],np.int64)
def form(L,i):return [{1<<j:int(L[A,j]) for j in i if L[A,j]} for A in range(4)]
def delta(Q):
    v={0:1}
    for q in Q:v=prod(v,q)
    return v

def X(A,L,P):
    QA=form(L,[2*i+a for i in A for a in range(2)]);PS=sum((P[i] for i in A),np.zeros((4,4),dtype=np.int64));H=dual(PS);x={}
    for a in range(4):
        for b in range(a+1,4):x=add(x,prod(QA[a],QA[b]),int(H[a,b]))
    return x,pf(PS)

def test(seed):
    rng=np.random.default_rng(seed)
    while True:
        P0=[rng.integers(-1,2,(4,2)) for _ in range(4)]
        if any(not np.any(mom(L0)) for L0 in P0): continue
        try: P0+=decomp(-sum(map(mom,P0)))
        except (StopIteration, AssertionError):continue
        P=list(map(mom,P0))
        if all(pf(sum((P[i] for i in A),np.zeros((4,4),np.int64))) for A in itertools.combinations(range(6),3)):break
    assert not np.any(sum(P));den=math.lcm(*(int(pf(sum((P[i] for i in A),np.zeros((4,4),np.int64)))) for A in itertools.combinations(range(6),3)))
    print("seed",seed,"den",den,"L max",max(np.max(np.abs(L0)) for L0 in P0))
    L=np.hstack(P0);Q=form(L,range(12));d4=delta(Q);data=[]
    for A in itertools.combinations(range(6),3):
        if 0 not in A:continue
        x,w=X(A,L,P)
        if not w:return
        v=prod(d4,x);data.append((v,v,den//int(w)))
    Cdata=[]
    for i in range(6):
        for j in range(6):
            if i!=j:
                f=prod(d4,{3<<(2*i):1});g=prod(d4,{3<<(2*j):1});w=pf((P[i]+P[j]))
                Cdata.append((f,g,int(w)*den))
    lb=L.copy();lb[:,::2]=-L[:,1::2];lb[:,1::2]=L[:,::2]
    def dward(f,A):
        g={}
        for j in range(12):g=add(g,D(f,j),int(lb[A,j]))
        return g
    def combine(td,fd,gd,transf,transg):
        T=np.zeros((len(C[fd]),len(C[gd])),np.int64)
        bound=0
        for f,g,c in td:
            F=vec(transf(f),fd);G=vec(transg(g),gd);bound+=abs(c)*int(np.max(np.abs(F)))*int(np.max(np.abs(G)));assert bound<2**60;T=T+c*np.outer(F,G)
        return T
    ident=lambda x:x
    t0=combine(data,5,6,lambda f:dward(f,0),ident);t1=combine(Cdata,5,6,lambda f:dward(f,0),ident)
    v=tuple(np.argwhere(t1!=0)[0]);assert int(t0[v])%int(t1[v])==0;ratio=-int(t0[v])//int(t1[v])
    # determine coefficient from one Ward entry, check all other entries independently.
    print('seed',seed,'ratio',ratio)
    td=data+[(f,g,c*ratio) for f,g,c in Cdata]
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
        A1=combine(td,7,7,lambda f:prod(e0,f),lambda g:prod(e1,g));A2=combine(td,7,7,lambda f:prod(e1,f),lambda g:prod(e0,g))
        assert int(np.max(np.abs(R)))+int(np.max(np.abs(A1)))+int(np.max(np.abs(A2)))<2**60
        R=R+A1-A2
    assert not np.any(R), ('crossR+',np.count_nonzero(R))
    R=np.zeros((len(C[5]),len(C[5])),np.int64)
    for j in range(6):
        A1=combine(td,5,5,lambda f:D(f,2*j),lambda g:D(g,2*j+1));A2=combine(td,5,5,lambda f:D(f,2*j+1),lambda g:D(g,2*j))
        assert int(np.max(np.abs(R)))+int(np.max(np.abs(A1)))+int(np.max(np.abs(A2)))<2**60
        R=R+A1-A2
    assert not np.any(R), ('crossR-',np.count_nonzero(R))
    # off-diagonal U(2) generators H^1_2 and H^2_1 (total H^I_I zero by bidegree 6,6).
    for i in [1,2]:
        R=np.zeros((len(C[7 if i==1 else 5]),len(C[5 if i==1 else 7])),np.int64)
        for j in range(12):
            e={1<<j:1}
            A1=combine(td,7,5,lambda f:prod(e,f),lambda g:D(g,j)) if i==1 else combine(td,5,7,lambda f:D(f,j),lambda g:prod(e,g))
            assert int(np.max(np.abs(R)))+int(np.max(np.abs(A1)))<2**60
            R=R+A1
        assert not np.any(R), ('H offdiag',i,np.count_nonzero(R))
    print('all 8 Qbar, 3 Rraising, 3 Rlowering, 2 offdiagonal H passed')
for seed in range(2):test(seed+5)
