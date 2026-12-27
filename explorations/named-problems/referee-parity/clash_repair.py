"""Repair of Q8' in the odd hyper-free models (frame 111p).  Look for r = order-2 isometry of I1 (the 3 directions fixed by the
orbifold, signature 1 left + 2 right) with r = -1 on the two right directions only (allowed in type II), and joint lifts
a=(right mult i) r, b=(right mult j) r commuting exactly with the orbifold group and closing on the lattice as Q8:
a^2=b^2, aba=b.  On right spinors r squares to -1, so the full group is then Z4:Z4 (extension of Q8 by c=(-1)^{F_R})."""
import sys; sys.path.insert(0,sys.argv[1]); from clash_check import *
def joint(s,i,j,Ma,Mb):
    n=s.N
    def rel(x):
        a,b=El(s.L,Ma,x[:n]),El(s.L,Mb,x[n:]); out=[]
        for u,v in ((a*i,i*a),(a*j,j*a),(b*i,i*b),(b*j,j*b),(a*a,b*b),(a*(b*a),b)):
            assert (u.M==v.M).all(); out+=[p-q for p,q in zip(u.a,v.a)]
        return out
    c=rel([F(0)]*(2*n)); K=10007; A=[]
    for t in range(2*n):
        x=[F(0)]*(2*n); x[t]=F(1,K); col=[]
        for y in [(p-q)%1 for p,q in zip(rel(x),c)]:
            z=int(y*K); col.append(z if z<K/2 else z-K)
        A.append(col)
    U,D,V=snf(np.array(A,dtype=object).T); m=len(c)
    rhs=[-sum((U[r,k]*c[k] for k in range(m)),F(0)) for r in range(m)]
    return all(isint(rhs[r]) for r in range(m) if (r>=2*n or D[r,r]==0))
s=Setup(*FR['5d-111p']); L=list(s.lifts()); Q=sp.Matrix(s.Q.tolist()); N=s.N
I1=[sp.Matrix(w) for w in s.Ibasis()]
# r=-1 on right 2-plane of I1 <=> r = -(reflection in a left (positive) vector v) on I1, +1 elsewhere
rs={}
P1=sp.Matrix.hstack(*I1); G1=P1.T*Q*P1; proj=P1*G1.inv()*P1.T*Q     # projector on I1
for t in itertools.product(range(-3,4),repeat=3):
    v=sum((c*w for c,w in zip(t,I1)),sp.zeros(N,1)); n=(v.T*Q*v)[0]
    if n<=0: continue
    r=sp.eye(N)-2*proj+2*v*(v.T*Q)/n
    assert r*r==sp.eye(N); rs[tuple(r)]=r
def toM(Lm,r):
    D=sp.eye(N); D[2:6,2:6]=sp.Matrix(Lm); M=s.Pi*D*r*s.P
    if not all(x.q==1 for x in M): return None
    return np.array([[int(M[a,b]) for b in range(N)] for a in range(N)],dtype=object)
RK=(np.array(RI)@np.array(RJ)).tolist(); I4=[[int(a==b) for b in range(4)] for a in range(4)]
ok=[r for r in rs.values() if toM(RI,r) is not None]
print("symmetries r with one left +1 and two right -1 directions:",len(ok),flush=True)
G0=Group([L[0][1],L[0][2]]); 
Z=cycles(G0.tab); one=sp.eye(N)
for b,(k,i,j) in enumerate(L):
    S=s.secs(i,j)
    if not all(s.levelmatch(S[x]) for x in ('-1','i','j','k')): continue
    al=alpha(s.L,G0,Group([i,j])); d=max((sum(c*al(*x) for x,c in z.items())%1).denominator for z in Z)
    r_=s.spectrum(i,j); nv=5+sum(round(r_[x][1].real/4) for x in ('-1','i','j','k'))
    res=[]
    for lab,(x,y) in {'(i r, j r, k)':(RI,RJ),'(j r, k r, i)':(RJ,RK),'(k r, i r, j)':(RK,RI)}.items():
        res.append((lab,sum(joint(s,i,j,toM(x,r),toM(y,r)) for r in ok)))
    print("lift",b,"n_V",nv,"relative class order",d,"| working r:",res,flush=True)
