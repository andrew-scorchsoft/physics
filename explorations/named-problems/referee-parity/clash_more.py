"""(1) same test in frame 222a. (2) In the two hyper-free odd models (111p) try to repair Q8' by an extra lattice symmetry r of
K=U+D4(-1): signs on the axes x,y,z times products of up to two reflections in short vectors of the complement I1.
Single-element test: is there a lift of a' = (right mult by i, j or k) x r commuting exactly with the orbifold group?"""
import sys; sys.path.insert(0,sys.argv[1]); from clash_check import *
def solve1(s,i,j,Ma):
    n=s.N
    def rel(x):
        a=El(s.L,Ma,x); out=[]
        for u,v in ((a*i,i*a),(a*j,j*a)): out+=[p-q for p,q in zip(u.a,v.a)]
        return out
    c=rel([F(0)]*n); K=10007; A=[]
    for t in range(n):
        x=[F(0)]*n; x[t]=F(1,K); col=[]
        for y in [(p-q)%1 for p,q in zip(rel(x),c)]:
            z=int(y*K); col.append(z if z<K/2 else z-K)
        A.append(col)
    U,D,V=snf(np.array(A,dtype=object).T); m=2*n
    rhs=[-sum((U[r,k]*c[k] for k in range(m)),F(0)) for r in range(m)]
    return all(isint(rhs[r]) for r in range(m) if (r>=n or D[r,r]==0))
def odd(s,b): return b
if sys.argv[2]=='a':
    s=Setup(*FR['5d-222a']); cnt=Counter()
    for k,i,j in s.lifts():
        r=s.spectrum(i,j)
        if not all(r['lm'].values()): continue
        nv=5+sum(round(r[x][1].real/4) for x in ('-1','i','j','k')); nh=sum(round(r[x][0].real/4) for x in ('-1','i','j','k'))
        cnt[(nv,nh,solve(s,i,j) is not None)]+=1
    print("222a (n_V,n_H,Q8' closes):",dict(cnt))
else:
    s=Setup(*FR['5d-111p']); L=list(s.lifts()); Q=sp.Matrix(s.Q.tolist()); N=s.N
    I1=[v for v in s.Ibasis()]; vecs=[]
    for t in itertools.product((-2,-1,0,1,2),repeat=len(I1)):
        v=sum((c*sp.Matrix(w) for c,w in zip(t,I1)),sp.zeros(N,1))
        if (v.T*Q*v)[0]!=0 and next(x for x in t if x)>0: vecs.append(v)
    rf=lambda v:sp.eye(N)-2*v*(v.T*Q)/(v.T*Q*v)[0]
    uniq={}
    for v in vecs: m=rf(v); uniq[tuple(m)]=m
    refl1=list(uniq.values()); iso={tuple(sp.eye(N)):sp.eye(N)}
    for m in refl1: iso[tuple(m)]=m
    for a in refl1:
        for b in refl1:
            m=a*b
            if m*m==sp.eye(N): iso[tuple(m)]=m      # order 2 products only
    print("complement rank",len(I1),"reflections",len(refl1),"isometries of I1 tried",len(iso),flush=True)
    ax=[sp.Matrix(a) for a in s.ax]; RK=(np.array(RI)@np.array(RJ)).tolist(); good=[]
    for e in itertools.product((1,-1),repeat=3):
        S=sp.eye(N)
        for x,v in zip(e,ax):
            if x<0: S=rf(v)*S
        for m in iso.values():
            for nm,Lm in (('i',RI),('j',RJ),('k',RK)):
                D=sp.eye(N); D[2:6,2:6]=sp.Matrix(Lm); M=s.Pi*D*S*m*s.P
                if all(x.q==1 for x in M):
                    good.append((nm,e,(S*m).trace(),np.array([[int(M[a,b]) for b in range(N)] for a in range(N)],dtype=object)))
    print("lattice symmetries found",len(good),flush=True)
    for b in (0,21):
        k,i,j=L[b]; res=Counter(); 
        for nm,e,tr,M in good: res[(nm,e,int(tr)-0,solve1(s,i,j,M))]+=1
        print("lift",b); [print("   ",k,v) for k,v in sorted(res.items(),key=str) if k[3]]
        print("    not commuting:",sum(v for k,v in res.items() if not k[3]))
