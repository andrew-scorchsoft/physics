"""(i) closed formula for the full susy family at random c; (ii) f(TrW) deformations; (iii) 9-block su2/trace split; (iv) moment/chi^4 rescaling (d,t) test"""
import random
from susy_full import *
from split import solveV, reg, ker, MC, rowsB, Q4
from model import *
p=1000003; inv=lambda a:pow(a,-1,p)
random.seed(1)
def formula(c):
    I1=c[0]*c[1]*inv(c[3]**2)%p; I2=c[0]*c[2]*inv(c[4]*c[5])%p; r=I1*inv(I2)%p
    return [16*I1*I1%p,-8*I1%p,32*I1*r%p,4*r*r%p,-4*r%p,1]
for _ in range(4):
    c=tuple(random.randrange(2,p) for _ in range(6)); n,res=analyse(c,p)
    ok=all(m==1 and [a*inv(Y[5])%p for a in Y]==formula(c) for q,l,m,ys in res for Y in ys)
    print("random c",c,"ker",n,"all",len(res),"charges match closed formula:",ok); assert ok and n==8
# (iv)
for (d,t) in ((1,1),(2,inv(2)),(inv(2),1),(inv(2),p-1)):
    sol=[I for I in ([inv(d)]) if 16*d*I*I%p==16*t%p]; print("moment^2 x",d if d<9 else '1/2',"chi^4 x",t if t<9 else ('-1' if t==p-1 else '1/2'),"-> susy I1 exists:",bool(sol))
# (iii) split blocks: trace part of l and X
def splitblock(b,posX,posL):
    """return dict of sub-blocks by (X trace?, #trace lambdas) in basis change: E11=(tr+h)/2,E22=(tr-h)/2"""
    pass
def chg(b):
    """rewrite block in basis where gl entry 0 -> trace-part (coefficient of 1), entry 3 -> h=diag(1,-1): M=t*1+h*diag; E11 comp=t+h,E22=t-h"""
    def B_(i):
        f=bos[i]
        if f[0]!='X' or f[2] in(1,2): return [(i,1)]
        return [(B['X',f[1],0],1),(B['X',f[1],3],1 if f[2]==0 else -1)]
    def F_(i):
        f=fer[i]
        if f[0]!='l' or f[3] in(1,2): return [(i,1)]
        return [(F['l',f[1],f[2],0],1),(F['l',f[1],f[2],3],1 if f[3]==0 else -1)]
    r=defaultdict(int)
    for (i,f,g),v in b.items():
        for a,x in B_(i):
            for q,y in F_(f):
                for h,z in F_(g): r[a,q,h]+=v*x*y*z
    return {k:v for k,v in r.items() if v}
nb_=[chg(b) for b in BL]
isT=lambda i:bos[i][0]=='X' and bos[i][2]==0
isL=lambda i:fer[i][0]=='l' and fer[i][3]==0
parts=[]
for n,b in enumerate(nb_):
    s=defaultdict(dict)
    for k,v in b.items(): s[isT(k[0]),isL(k[1])+isL(k[2])][k]=v
    for kk,d in s.items(): parts.append((n+1,kk,reg(d)))
print("independent gauge-covariant Yukawa tensors:",[(n,k) for n,k,_ in parts])
import split
for trial in range(3):
    cs=[random.randrange(2,p) for _ in parts]; bc=[(c,d) for c,(n,k,d) in zip(cs,parts)]
    K=ker(bc); print("random 9-block coefs: cubic nullity",len(K),end=' ')
    wv=[r for _,r in weightvecs(K)]
    print("dim allowed V (all charges)",len(solveV(bc,wv)),flush=True)
# force only one constraint etc: which ratio needed?
ix={(n,k):j for j,(n,k,_) in enumerate(parts)}
for trial in range(2):
    cs=[random.randrange(2,p) for _ in parts]
    cs[ix[6,(False,1)]]=cs[ix[6,(False,0)]]*cs[ix[5,(False,1)]]*inv(cs[ix[5,(False,0)]])%p
    bc=[(c,d) for c,(n,k,d) in zip(cs,parts)]; K=ker(bc); wv=[r for _,r in weightvecs(K)]
    print("9-block with c5'/c5=c6'/c6: nullity",len(K),"dim allowed V",len(solveV(bc,wv)),flush=True)
