import sympy as S
import itertools,functools
t=S.symbols('t', real=True)
sn=2*t/(1+t*t);cs=(1-t*t)/(1+t*t)
I=S.I
def v(*x):return S.Matrix([*x,*([0]*(10-len(x)))])
eta=S.diag(-1,*([1]*9))
ks=[v(1,0,0,1),v(1,0,0,-1),v(-S.Rational(1,2),-sn/2,0,-cs/2),v(-S.Rational(1,2),-sn/2,0,-cs/2),v(-S.Rational(1,2),sn/2,0,cs/2),v(-S.Rational(1,2),sn/2,0,cs/2)]
es=[v(0,1,I,0),v(0,1,-I,0),v(0,cs,-I,-sn),v(0,cs,-I,-sn)]
ns=[v(0,cs,0,-sn),v(0,0,1,0),v(0,0,0,0,1)]
K=S.zeros(6)
for a,b in itertools.combinations(range(6),2):
    K[a,b]=S.Symbol(f'k{a}{b}');K[b,a]=-K[a,b]
# use simple sparse polynomial recursion, keep products unsummed at leaf.
def pf_terms(vv):
    A=[[S.factor((vv[a].T*eta*vv[b])[0]) for b in range(12)] for a in range(12)]
    @functools.lru_cache(None)
    def go(mask):
        if not mask:return {():S.Integer(1)}
        i=(mask&-mask).bit_length()-1;tail=mask^(1<<i)
        out={};order=0
        while tail:
            j=(tail&-tail).bit_length()-1;tail^=1<<j
            if A[i][j] and i//2!=j//2:
                for mon,c in go(mask^(1<<i)^(1<<j)).items():
                    pair=(i//2,j//2)
                    new=tuple(sorted((pair,)+mon))
                    term=(-1)**order*A[i][j]*c
                    out[new]=out.get(new,0)+term
            order+=1
        return out
    return {mon:S.factor(c) for mon,c in go((1<<12)-1).items() if S.factor(c)!=0}
rows=[pf_terms(list(itertools.chain.from_iterable(zip(ks,es+[e,e])))) for e in ns]
print([len(x) for x in rows])
assert not rows[2]
assert set(rows[0])==set(rows[1])
assert all(S.factor(rows[0][m]+rows[1][m])==0 for m in rows[0])
print("trace zero before spin sum for every K and rational scattering angle")
def pf_terms_sub(ids,polars):
    vv=list(itertools.chain.from_iterable((ks[i],polars[i]) for i in ids))
    A=[[S.factor((vv[a].T*eta*vv[b])[0]) for b in range(len(vv))] for a in range(len(vv))]
    @functools.lru_cache(None)
    def go(mask):
        if not mask:return {():S.Integer(1)}
        i=(mask&-mask).bit_length()-1;tail=mask^(1<<i)
        out={};order=0
        while tail:
            j=(tail&-tail).bit_length()-1;tail^=1<<j
            if A[i][j] and i//2!=j//2:
                for mon,c in go(mask^(1<<i)^(1<<j)).items():
                    pair=(ids[i//2],ids[j//2])
                    new=tuple(sorted((pair,)+mon))
                    term=(-1)**order*A[i][j]*c
                    out[new]=out.get(new,0)+term
            order+=1
        return out
    return {mon:S.factor(c) for mon,c in go((1<<len(vv))-1).items() if S.factor(c)!=0}
active=[]
for i in range(6):
    ids=[j for j in range(6) if j!=i]
    pols=[es+[e,e] for e in ns]
    rr=[pf_terms_sub(ids,p) for p in pols]
    for j in range(6):
        if i==j:continue
        out={}
        for ss,p in enumerate(pols):
            cur=S.factor((p[i].T*eta*ks[j])[0])
            wt=1 if ss<2 else -6
            for m,c in rr[ss].items():out[m]=out.get(m,0)+wt*cur*c
        out={m:S.factor(c) for m,c in out.items() if S.factor(c)!=0}
        if out:
            active.append(i)
            print("nonzero",i+1,j+1,len(out),next(iter(out.items())))
            if i==2:
                assert S.factor(out[((0,1),(0,3),(1,4),(3,5),(4,5))]+16*t*t/(1+t*t)**2)==0
            break
    else:print("zero current",i+1)

assert active==[2,3]
