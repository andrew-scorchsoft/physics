import pickle, numpy as np, itertools, math
L,sign,pairs=pickle.load(open("b2.pkl","rb")); NL=len(L); k=2
Qs=list(itertools.product(range(NL),repeat=k)); qidx={q:i for i,q in enumerate(Qs)}
As=list(itertools.product(range(4),repeat=k))
nonzero=sorted(set().union(*L)-{0})
cont={P:[i for i in range(NL) if P in L[i]] for P in nonzero}
d=4; lam=0.5; pi=(2-1)/(16-1)
def check(fa,fb,label):
    # fa,fb: arrays over Qs of answer index into As
    def sA(x,P,i): return sign[(x[i],As[fa[qidx[x]]][i],P[i])]
    def sB(y,P,i): return sign[(y[i],As[fb[qidx[y]]][i],P[i])]
    total_lhs=0; total_bound=0; worst_es=0
    # exact value via pairs
    val=0
    for pp in itertools.product(pairs,repeat=k):
        x=tuple(p[0] for p in pp); y=tuple(p[1] for p in pp)
        val+=all(sA(x,[p[2] for p in pp],i)==sB(y,[p[2] for p in pp],i) for i in range(k))
    val/=len(pairs)**k
    lhs_sum=1.0; bound_sum=1.0
    for S in [s for r in range(1,k+1) for s in itertools.combinations(range(k),r)]:
        Sc=[i for i in range(k) if i not in S]
        outs=list(itertools.product(pairs,repeat=len(Sc)))
        lhsS=0
        termsU={U:[0.0,0.0] for r in range(len(S)+1) for U in itertools.combinations(S,r)}
        for PS in itertools.product(nonzero,repeat=len(S)):
            P=[None]*k
            for i,p in zip(S,PS): P[i]=p
            cP=0
            for out in outs:
                edges=[[(a,b) for a in cont[P[i]] for b in cont[P[i]] if a!=b] for i in S]
                def build(xs_S,xs_out):
                    x=[None]*k
                    for i,v in zip(S,xs_S): x[i]=v
                    for i,v in zip(Sc,xs_out): x[i]=v
                    return tuple(x)
                xo=[o[0] for o in out]; yo=[o[1] for o in out]
                f=lambda xS: np.prod([sA(build(xS,xo),P,i) for i in S])
                g=lambda yS: np.prod([sB(build(yS,yo),P,i) for i in S])
                c=np.mean([f([e[0] for e in E])*g([e[1] for e in E]) for E in itertools.product(*edges)])
                cP+=c/len(outs)
                # conditional norms
                es=0
                for r in range(len(S)+1):
                    for U in itertools.combinations(S,r):
                        def cn(h):
                            vals=[]
                            for xU in itertools.product(*[cont[P[i]] for i in U]):
                                rest=[i for i in S if i not in U]
                                avg=np.mean([h([dict(zip(U,xU)+list(zip(rest,xr))) if False else {**dict(zip(U,xU)),**dict(zip(rest,xr))}[i] for i in S]) for xr in itertools.product(*[cont[P[i]] for i in rest])])
                                vals.append(avg**2)
                            return np.mean(vals)
                        nf,ng=cn(f),cn(g)
                        es+=lam**len(U)*math.sqrt(nf*ng)
                        termsU[U][0]+=nf/len(outs); termsU[U][1]+=ng/len(outs)
                worst_es=max(worst_es,abs(c)-es)
            lhsS+=pi**len(S)*abs(cP)
        bS=sum(pi**len(S)*lam**len(U)*math.sqrt(a*b) for U,(a,b) in termsU.items())
        # A4-type bound with g_r replaced by min(1,(sqrt15/sqrt d)^r)
        a4=sum((lam*pi*(d*d-1))**len(U)*(pi*(d+1)**2*min(1,math.sqrt(15/d))**(len(S)-len(U)))**1 for U in termsU) 
        print(f"  S={S}: sum pi^|S||c_P|={lhsS:.4f}  ES/CS bound={bS:.4f}  A4-route bound={a4:.4f}")
        lhs_sum+=lhsS; bound_sum+=bS
    print(label,"value",val,"2^m*value",val*2**k,"<= sum|.|",lhs_sum,"<= assembled",bound_sum,"; max(|c|-ES bound) per (P,out) =",worst_es)
best=np.load("best2.npy"); check(best[0],best[1],"best heuristic")
rng=np.random.default_rng(5)
for t in range(2):
    check(rng.integers(16,size=len(Qs)),rng.integers(16,size=len(Qs)),f"random{t}")
b1=np.load("best1.npy")
prod=np.array([As.index((b1[0][q[0]],b1[0][q[1]])) for q in Qs]); prodb=np.array([As.index((b1[1][q[0]],b1[1][q[1]])) for q in Qs])
check(prod,prodb,"product of optimal single-block")
