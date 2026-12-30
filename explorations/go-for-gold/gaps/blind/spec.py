from build import *; import math
from scan import exps
def mults(cp,N,lev=3):   # phase-graded number of left oscillator states by level (24 oscillators)
    l=exps(cp,N); T=[[0]*N for _ in range(lev+1)]; T[0][0]=1
    for n in range(1,lev+1):
        for a in range(N):
            for _ in range(l[a]):
                U=[r[:] for r in T]
                for L in range(n,lev+1):
                    for b in range(N): U[L][(b+a)%N]+=U[L-n][b]
                T=U
    return T
c1=fr['1^4 2^-2 4^-2 8^4']; T=mults(c1,8)
print('case1 level1 phases (= half-BPS index of KK charge q mod 8):',T[1],'sum',sum(T[1])); print('   level2:',T[2])
# minimal Leech vectors in the coinvariant lattice, orbit lengths
mins=[]
for i in range(24):
    for j in range(i):
        for s in(4,-4):
            for t in(4,-4):
                v=np.zeros(24,int);v[i]=s;v[j]=t;mins.append(v)
for x in code:
    if wt(x)==8:
        idx=np.nonzero(vec(x))[0]
        for m in range(128):
            s=[(-1)**(m>>k&1) for k in range(7)]; s.append(int(np.prod(s))); v=np.zeros(24,int); v[idx]=2*np.array(s); mins.append(v)
for x in code:
    e=1-2*vec(x)
    for i in range(24):
        v=np.ones(24,int); v[i]=-3; mins.append(v*e)
mins=np.array(mins); assert len(mins)==196560 and ((mins**2).sum(1)==32).all()
X=np.rint(mins@Li).astype(int); assert (X@L==mins).all()
def orb(g,K,N):
    Y=X[((X@G@K.T)==0).all(1)]; C=Counter()
    for y in Y:
        z=y@g;n=1
        while (z!=y).any(): z=z@g;n+=1
        C[n]+=1
    return len(Y),dict(C)
g=F[c1]; print('   norm-4 vectors of coinvariant lattice, by orbit length:',orb(g,ker(g-I),8))
for name in ['1^2 2^-1 3^-2 4^1 6^1 8^-2 12^-1 24^2','1^1 3^-1 4^1 6^1 8^-1 24^1','4^-1 8^-1 12^1 24^1']:
    g=F[fr[name]]; d=dict(fr[name]); d[6]-=2; d[1]=d.get(1,0)+4
    M=mults([(k,v) for k,v in d.items() if v],24); l=M[1]
    st=[8*l[q]+4*l[(q-4)%24]+4*l[(q+4)%24] for q in range(24)]
    ix=[2*l[q]-l[(q-4)%24]-l[(q+4)%24] for q in range(24)]
    print(name,'\n left phases',l,'\n massless-6D states per q',st,sum(st),'\n vec-hyper type index',ix,'\n level2 left phases',M[2],'\n norm-4 orbits',orb(g,ker(g@g-g+I),24))
