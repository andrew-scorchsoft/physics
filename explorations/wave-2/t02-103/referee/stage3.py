"""adds the remaining superamplitude conditions: no spurious pole at [ij]=0 (i,j tagged) / <ij>=0 (i,j untagged), and right collinear residue when i,j adjacent"""
from stage2 import *
import stage2
SGN=int(__import__("os").environ.get("SGN","-1"))
swap=lambda K:Kin(K.lt,K.la)
def solvepts(vecs,rhs): # 2 unknowns c: sum c_t vecs[t]=rhs
    (a,b),(c,d)=vecs;D=inv(a*d-b*c);return ((rhs[0]*d-rhs[1]*c)*D%P,(a*rhs[1]-b*rhs[0])*D%P)
def kin_nonadj(i,j,br):
    """[ij]=0 (br 0) or <ij>=0 (br 1)"""
    rest=[t for t in range(6) if t not in(i,j)]
    la=[[R(),R()] for _ in range(6)];lt=[[R(),R()] for _ in range(6)];c=R();lt[j]=[c*v%P for v in lt[i]]
    solve2(la,lt,rest[0],rest[1],tot(la,lt,[i,j]+rest[2:]));K=Kin(la,lt);return K if br==0 else swap(K)
def Bform(x,la5,lt5,S5,br):
    """linear form (small unknowns) for the 5pt function with tag set S5"""
    st=x.st;m=rnd.choice([t for t in range(5) if t not in S5])
    J4=tuple(sorted((t-m)%5 for t in S5))
    if br==1:J4=tuple(t for t in(1,2,3,4) if t not in J4)
    key=rnd.choice([q for q in st['keys'] if q[1]==J4]);K,f=split(la5,lt5,m,br);c,sg=st['comps'][key][0]
    A,own=residue_row(c,K);w=sg*inv(f*factor(key,K,br));o=st['off'][key]
    B=x.B
    return (B[:,:x.na].dot(np.array(A,dtype=object))+B[:,o:o+len(own)].dot(np.array(own,dtype=object)))*w%P
def coll_eq(x,i,br):
    S=x.S;j=(i+1)%6;la5,lt5=kin5();K0,_=split_xy(la5,lt5,br)
    K0,xx,yy=K0
    inv_rot=[(t-i)%6 for t in range(6)];K=rotkin(K0,inv_rot)  # leg t of K = leg (t-i) of K0
    KK=K if br==0 else swap(K);SS=S if br==0 else tuple(t for t in range(6) if t not in S)
    N,rk=leftnull(Mmat(KK,SS if False else S,comp=(br==1)));out=[]
    assert rk==3
    # third tagged leg s'
    sp=next(t for t in SS if t not in(i,j));q5=((sp-i)%6)-1   # position in 5pt with P=0
    S5=tuple(sorted((0,q5)));B=Bform(x,la5,lt5,S5,br)
    a12=KK.a[i][j]
    laP=(la5 if br==0 else lt5)[0]
    lsp=KK.la[sp];aPs=(laP[0]*lsp[1]-laP[1]*lsp[0])%P
    g=SGN*psign([i,j,sp])*aPs*inv(xx*yy%P*a12%P*a12)%P
    v0=[0]*6;v0[i]=-a12*yy%P;v0[j]=a12*xx%P
    mu=[R(),R()]
    ltP=(lt5 if br==0 else la5)[0]
    # lt_j -> yy ltP + eps mu ; [ij] = eps*xx*[P mu] ; v0.lt gains a12*xx*mu*eps
    s1=a12*xx%P*((ltP[0]*mu[1]-ltP[1]*mu[0])%P)%P
    d=[0]*6;o1,o2=[t for t in range(6) if t not in(i,j)][:2]
    d[o1],d[o2]=solvepts((KK.lt[o1],KK.lt[o2]),[-a12*xx%P*m%P for m in mu])
    def w(I,v):
        a,b,c=I;return (v[a]*KK.a[b][c]-v[b]*KK.a[a][c]+v[c]*KK.a[a][b])%P
    der=[]
    for pi in PIS:
        I=states(S,pi);sg=1
        if br==1:
            Ic=[tuple(t for t in range(6) if t not in J) for J in I]
            for J,Jc in zip(I,Ic):sg*=psign(list(J)+list(Jc))
            I=Ic
        w0=[w(J,v0) for J in I[:3]];w1=[w(J,d) for J in I[:3]]
        assert sum(1 for z in w0 if z==0)>=1
        der.append((sg,(w1[0]*w0[1]%P*w0[2]+w0[0]*w1[1]%P*w0[2]+w0[0]*w0[1]%P*w1[2])%P))
    T=[x.full(t,K) for t in range(6)];iv=inv(s1)
    for n in N:
        e=np.zeros(x.n,dtype=np.int64);r=0
        for t in range(6):
            e=(e+n[t]*der[t][0]%P*T[t])%P;r=(r+n[t]*der[t][1])%P
        rhs=np.array([int(b)*r%P*g%P*iv%P for b in B],dtype=np.int64)
        e[:x.ns]=(e[:x.ns]-rhs)%P;out.append(e)
    return out
def split_xy(la5,lt5,br):
    A,B=(la5,lt5) if br==0 else (lt5,la5)
    x,y=R(),R();l1=[R(),R()];l2=[(A[0][c]-x*l1[c])*inv(y)%P for c in range(2)]
    a=[l1,l2]+[A[t] for t in range(1,5)];b=[[x*B[0][c]%P for c in range(2)],[y*B[0][c]%P for c in range(2)]]+[B[t] for t in range(1,5)]
    return (Kin(a,b) if br==0 else Kin(b,a),x,y),None
def pairs(S):
    out=[]
    for i,j in itertools.combinations(range(6),2):
        if (i in S)!=(j in S):continue
        br=0 if i in S else 1;d=(j-i)%6
        if d==1:out.append(('adj',i,br))
        elif d==5:out.append(('adj',j,br))
        else:out.append(('non',(i,j),br))
    return out
def extra(x,seed,nnon,nadj,useadj=True):
    rnd.seed(seed);out=[]
    for kind,ij,br in pairs(x.S):
        if kind=='non':
            for _ in range(nnon):
                K=kin_nonadj(ij[0],ij[1],br);N,rk=leftnull(Mmat(K,x.S));assert rk==3,(rk,ij,br)
                T=[x.full(t,K) for t in range(6)]
                for n in N:
                    e=np.zeros(x.n,dtype=np.int64)
                    for a,b in zip(n,T):e=(e+a*b%P)%P
                    out.append(e)
        elif useadj:
            for _ in range(nadj):out+=coll_eq(x,ij,br)
    return np.array(out)
def _ex(a):return extra(_xx,*a)
def runS(st,S,quad,even,nnon=None,nadj=None,useadj=True):
    global _xx;x=Six(st,S,quad,even);_xx=x
    n=nnon or max(12,x.n//8);m=nadj or max(12,x.n//8)
    with Pool(2) as po:E=np.vstack(po.map(_ex,[(100+c,n//8+1,m//8+1,useadj) for c in range(8)]))
    fr,rel,sm=solve6(x,extra_rows=E);return x,fr,rel
def rep(st,k,label,S,quad,even,**kw):
    t=time.time();nh,nc=len(st['head']),len(st['contact']);x,fr,rel=runS(st,S,quad,even,**kw)
    print(label,'S',S,'even',even,': free',fr,'(six-field local',fr-(x.ns+x.nq-len(rel)),') relations',len(rel),'a-only [F..,G..,aa,ab,bb]:',[[rat(v) for v in r] for r in elim(rel,nh,nc)[0]] if rel else [],round(time.time()-t),'s',flush=True)
    return x,rel
import time
if __name__=="__main__":
    k=int(sys.argv[1]);st=reduce(stage1(k,False));q=k==2
    for S in((0,1,2),(0,1,3),(0,2,4)):
        if k<2:
            rep(st,k,'no parity, spurious only',S,q,(),useadj=False)
        rep(st,k,'no parity',S,q,())
    for D in(1,2,3,4):
        o=orbit(D);S={1:(0,1,2)}.get(D,(0,1,3));ev=[p for z,p in o if z==S];rep(st,k,f'drop {D} parity',S,q,ev)
