"""Upper bound on the coarseness restricted to BPS (null) charges, for the models with N>8.
In each sector we demand that a massless state (Delta=0) exists for EVERY g-phase that spin allows; then the class is certainly light.
usage: knull.py reps.npz shape..."""
import sys
from kfull import *
from collections import defaultdict
def run2(m):
    q=name(m);T=R[q].astype(object);I24=np.eye(24,dtype=object);inf=info(m);N,lam=inf['N'],inf['lam'];Nh=N*lam
    BI=intker(T-I24);GI=BI@Gr@BI.T;r=len(BI);GIi=np.array(frac_inv(GI),dtype=object)
    sm=pari.matsnf(pm(GI),1);V,S=np_(sm[1]),np_(sm[2]);s=[abs(int(S[i,i])) for i in range(r)]
    cls=lambda y:tuple(int(t)%k for t,k in zip(y@V,s));Vi=np.array(frac_inv(V),dtype=object)
    qf=lambda c:(lambda y:sum(y[i]*GIi[i,j]*y[j] for i in range(r) for j in range(r))/2)(np.array(c,dtype=object)@Vi)
    allg=list(itertools.product(*[range(k) for k in s]));qg={c:F(qf(c))%1 for c in allg}
    zero=tuple([0]*r)
    good={}                                       # d -> gamma -> set of phase offsets at Delta=0 (relative; p_perp=0 ground phase = 0)
    for d in [t for t in range(1,N+1) if N%t==0]:
        md=powshape(m,d) if d<N else {1:24};E=info(md)['E']
        ts=[t for t in range(N) if N//gcd(N,t) in inf['O']]
        modes=[(F(d*t%N,N) or F(1),t) for t in ts]+[(F(1),t) for t in ts if d*t%N==0]
        reach=defaultdict(set);reach[F(0)].add(0);todo=[(F(0),0)]   # energy -> phases
        while todo:
            e,a=todo.pop()
            for x,t in modes:
                if e+x<=-E and (a+t)%N not in reach[e+x]: reach[e+x].add((a+t)%N);todo.append((e+x,(a+t)%N))
        P=I24
        for _ in range(d):P=P@T
        Md=intker(P-I24) if d<N else I24
        K=intker(Md@Gr@BI.T);K=K@Md if len(K) else np.zeros((0,24),dtype=object)
        res=defaultdict(set)
        if len(K)==0:
            for g in allg: res[g]|=reach.get(-E,set())
            good[d]=res;continue
        C=Gr@K.T;ker=intker(C);A={zero};gens=[cls(x@Gr@BI.T) for x in ker];fr=set(A)
        while fr:
            fr={tuple((x+y)%k for x,y,k in zip(a,g,s)) for a in fr for g in gens}-A;A|=fr
        H=pari.mathnf(pm(C).mattranspose(),1);W=np_(H[1])[:,-len(K):].T;assert ((W@C)==np.eye(len(K),dtype=object)).all()
        for a in A: res[a]|=reach.get(-E,set())
        GK=K@Gr@K.T;GKi=pm(GK)**-1;den=int(GKi.denominator());Gd=np_(GKi*den)
        TK=W@T@Gr@K.T                              # action on K*
        bound=int(F(-2*E*den))
        if bound>0:
            M=np_(pari.qfminim(GKi*den,bound,pari('10^7'),2)[2]).T;seen=set()
            for z in list(M)+[-z for z in M]:
                if tuple(z) in seen: continue
                orb=[tuple(z)];w=z@TK
                while tuple(w)!=tuple(z): orb.append(tuple(w));w=w@TK
                seen|=set(orb);l=len(orb);e=F(int(z@Gd@z),2*den);rem=-E-e
                if rem<0 or rem not in reach: continue
                off={(i*(N//l)+t)%N for i in range(l) for t in reach[rem]}
                if d==N and l%2==0:                # lift sign of g^l on |p>, p a Leech vector over z (depends only on p, checked mod I)
                    v=z@W;Pl=I24
                    # choose p fixed by g^l only up to its I part: g^l fixes both parts of p, hence p
                    for _ in range(l//2):Pl=Pl@T
                    if int(v@Pl@Gr@v)%2: off={(t+N//(2*l)) %N if (N%(2*l)==0) else t for t in off}
                g0=cls(z@W@Gr@BI.T)
                for a in A: res[tuple((x+y)%k for x,y,k in zip(g0,a,s))]|=off
        good[d]=res
    n1=int((-inf['E']*Nh)%lam) if lam>1 else 0
    ans=None;unt={}
    for k in [t for t in range(1,N+1) if N%t==0]:
        bad=None
        for j in range(Nh):
            for g in allg:
                kg=tuple((k*t)%u for t,u in zip(g,s))
                for y in range(N):
                    if (F(j*j*n1,Nh)+F(j*y,N)+qg[g])%1: continue
                    J=(k*j)%N;d=gcd(J,N)
                    if (k*j)%Nh==0 and lam==1:       # untwisted: exact phase
                        a=(-k*y)%N;s0=good[N].get(kg,set())
                        if not(a in s0 or -a%N in s0): 
                            if not(kg==zero and a==0): bad=(j,y,g)
                    elif len(good[d].get(kg,()))<d: bad=(j,y,g)
                    if bad:break
                if bad:break
            if bad:break
        # separately: are all BPS classes with k*j=0 mod N (untwisted, exact phases) light?
        if not bad: ans=k;break
        if lam==1:
            unt[k]=all((-k*y)%N in good[N].get(kg,()) or (k*y)%N in good[N].get(kg,()) or (kg==zero and (k*y)%N==0)
                for j in range(N) if k*j%N==0 for g in allg for kg in [tuple((k*t)%u for t,u in zip(g,s))] for y in range(N) if (F(j*y,N)+qg[g])%1==0)
    return N,lam,ans,'untwisted part fine at k:',unt
for q in sys.argv[2:]:
    m=next(x for x in shapes if name(x)==q);print(q,'N,lam,k_null <=',run2(m),flush=True)
