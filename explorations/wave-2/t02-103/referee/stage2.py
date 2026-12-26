from stage1b import *
from orbit import orbit
from multiprocessing import Pool
def rotkin(K,seq): return Kin([K.la[i] for i in seq],[K.lt[i] for i in seq])
class Six:
    """T(S,pi) = known(a) + 5pt-derived + locals. small unknowns: st['head']+st['contact'] (+ quads)"""
    def __init__(x,st,S,quad=False,even=(),reflect=True,vec=False):
        x.st=st;x.S=S;x.k=st['k'];x.quad=quad;x.na=st['na']
        x.small=st['head']+st['contact'];x.ns=len(x.small);x.nq=3 if quad else 0
        x.B=np.array(st['basis'][x.small],dtype=object)
        x.c=[Comp(S,pi,x.k,quad) for pi in PIS];c=x.c[0];x.Ml=monos(9,x.k+1);x.Mo=c.Mo;x.even=even
        x.nl=[len(x.Ml)+(0 if pi in even else 5*len(x.Mo)) for pi in PIS]
        x.off=[];o=x.ns+x.nq
        for l in x.nl:x.off.append(o);o+=l
        x.n=o
    def nonlocal_row(x,t,K):
        """coefficients on small unknowns+quads, for pi index t"""
        c=x.c[t];st=x.st;A,q,_=baserow(c,K);v=[A[a] for a in range(x.na)]
        res=(x.B[:,:x.na].dot(np.array(v,dtype=object)))%P
        done=set()
        for i in c.neu:
            key,sg=keyof(c,i);rep=st['comps'][key][0]
            K0=rotkin(K,[(i+u)%6 for u in range(6)]);inv12=inv(K0.S(0,1))
            r=[w*inv12%P for w in frow(rep[0],K0)]
            dl=[]
            for d in rep[0].dbl:
                if d[0]!=0:continue
                pr=frozenset(((i)%6,(i+d[1])%6))
                w=dblrow(K0,0,d[1],x.k,False)
                r+=w if pr not in done else [0]*len(w);done.add(pr)
            o=st['off'][key];sgn=sg*rep[1]
            res=(res+sgn*(x.B[:,o:o+len(r)].dot(np.array(r,dtype=object))))%P
        return list(res)+q
    def loc(x,t,K):
        s=K.S;X9=[s(0,1),s(1,2),s(2,3),s(3,4),s(4,5),s(5,0),s(0,1,2),s(1,2,3),s(2,3,4)]
        own=evmon(x.Ml,X9)
        if x.Mo and PIS[t] not in x.even:
            mo=evmon(x.Mo,X9)
            for e in EPS:
                ee=K.eps(*e);own+=[ee*m%P for m in mo]
        return own
    def full(x,t,K):
        r=np.zeros(x.n,dtype=np.int64);v=x.nonlocal_row(t,K);r[:len(v)]=[int(a) for a in v]
        r[x.off[t]:x.off[t]+x.nl[t]]=x.loc(t,K);return r
    def eqs(x,K):
        N,r=leftnull(Mmat(K,x.S));T=[x.full(t,K) for t in range(6)];out=[]
        for nv in N:
            e=np.zeros(x.n,dtype=np.int64)
            for a,b in zip(nv,T):e=(e+a*b%P)%P
            out.append(e)
        return out
EPS=((0,1,2,3),(0,1,2,4),(0,1,3,4),(0,2,3,4),(1,2,3,4))
def frow(c,K):
    s=K.S;m5=evmon(c.M5,[s(2,3),s(3,4),s(4,5),s(0,1,2),s(5,0,1)]);own=[]
    prs=((2,3),(2,4),(3,4))
    for a,b in prs:
        e=(s(1,a)*s(0,b)-s(0,a)*s(1,b))%P;own+=[e*m%P for m in m5]
    for a,b in prs:
        e=K.eps(0,1,a,b);own+=[e*m%P for m in m5]
    return own
def baserow(c,K):
    """known part only, trimmed copy of Comp.row"""
    sv=(c.Ml,c.Mo,c.neu_f if hasattr(c,'neu_f') else None,c.dbl,c.M5)
    Ml,Mo,dbl,M5=c.Ml,c.Mo,c.dbl,c.M5;c.Ml,c.Mo,c.dbl,c.M5=[],[],[],[]
    try:return c.row(K)
    finally:c.Ml,c.Mo,c.dbl,c.M5=Ml,Mo,dbl,M5
def _w(a):
    rnd.seed(a[1]);out=[]
    for _ in range(a[0]):out+=_x.eqs(genkin())
    return np.array(out)
def solve6(x,seed=1,extra_rows=None,tailcols=None):
    global _x;_x=x;npt=x.n//2+20
    with Pool(2) as po:M=np.vstack(po.map(_w,[(npt//24+1,seed*1000+c) for c in range(24)]))
    if extra_rows is not None:M=np.vstack([M,extra_rows])
    h=x.ns+x.nq;M=np.hstack([M[:,h:],M[:,:h]]);n=M.shape[1]
    A=flint.nmod_mat(M.shape[0],n,M.flatten().tolist(),P);Rm,rk=A.rref();rel=[]
    for i in range(rk-1,-1,-1):
        if any(int(Rm[i,j]) for j in range(0,n-h)):break
        rel.append([int(Rm[i,j]) for j in range(n-h,n)])
    return x.n-rk,rel[::-1],h-len(rel)
def show(x,rel):
    nh=len(x.st['head']);nc=len(x.st['contact'])
    for r in rel:
        print('    a:',[rat(v) for v in r[:nh]],'contacts:',sum(1 for v in r[nh:nh+nc] if v),'quad[aa,ab,bb]:',[rat(v) for v in r[nh+nc:]])
from small import rat
def elim(rels,nh,nc):
    """relations among a & quad after eliminating contacts"""
    if not rels:return []
    M=[r[nh:nh+nc]+r[:nh]+r[nh+nc:] for r in rels];n=len(M[0])
    A=flint.nmod_mat(len(M),n,[v for r in M for v in r],P);Rm,rk=A.rref()
    return [[int(Rm[i,j]) for j in range(nc,n)] for i in range(rk) if not any(int(Rm[i,j]) for j in range(nc))],rk
if __name__=="__main__":
    k=int(sys.argv[1]);st=reduce(stage1(k,False));nh,nc=len(st['head']),len(st['contact'])
    for S in((0,1,2),(0,1,3),(0,2,4)):
        x=Six(st,S,quad=(k==2));fr,rel,sm=solve6(x);print('S',S,'no parity: free',fr,'relations',len(rel),'a-only:',[[rat(v) for v in r] for r in elim(rel,nh,nc)[0]] if rel else [],flush=True)
    for D in(1,2,3,4):
        o=orbit(D);S={1:(0,1,2)}.get(D,(0,1,3));ev=[p for q,p in o if q==S]
        x=Six(st,S,quad=(k==2),even=ev);fr,rel,sm=solve6(x)
        print('drop',D,'S',S,'parity: free',fr,'relations',len(rel),'a-only:',[[rat(v) for v in r] for r in elim(rel,nh,nc)[0]] if rel else [],flush=True)
