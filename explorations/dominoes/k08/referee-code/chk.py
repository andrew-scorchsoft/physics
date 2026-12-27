# exact, integer/Fraction only. Written independently from the TeX definitions.
import itertools, random
from fractions import Fraction as F
from collections import defaultdict
def run(g,n,i,l): return frozenset((g,(i+k)%n) for k in range(l))
def member(al,be,chi=None):
    """dict set->coef (LHS-RHS). groups named 'A0'.. 'B0'.."""
    G=[('A%d'%s,n,1) for s,n in enumerate(al)]+[('B%d'%t,n,0) for t,n in enumerate(be)]
    q=defaultdict(F)
    for idx in itertools.product(*[range(n) for _,n,_ in G]):
        L=frozenset().union(*[run(g,n,i,(n+1)//2 if p else (n-1)//2) for (g,n,p),i in zip(G,idx)])
        R=frozenset().union(*[run(g,n,i,(n-1)//2) for (g,n,p),i in zip(G,idx)])
        q[L]+=1;q[R]-=1
    grp={g:run(g,n,0,n) for g,n,_ in G}
    for k,c in (chi or {}).items(): q[frozenset().union(*[grp[x] for x in k])]-=F(c)
    allp=frozenset().union(*grp.values())
    return q,allp,grp
def canon(q,allp):
    o=min(allp);r=defaultdict(F)
    for X,c in q.items():
        Y=allp-X if o in X else X
        if Y:r[Y]+=c
    return {k:v for k,v in r.items() if v}
def superbal(q,allp):
    ps=sorted(allp)
    return all(sum(c for X,c in q.items() if (o in X)!=(p in X))==0 for o in ps for p in ps if o<p)
def sb3(a1,a2): return {('A0',):F(a2-a1,2),('A1',):F(a1-a2,2),('B0',):F(a1+a2,2)}
def star(q,allp,w):
    W=sum(w.values())
    # min over the hub's side: hub outside X costs w(X); hub inside costs w(comp)
    return sum(c*min(sum(w[p] for p in X),sum(w[p] for p in allp-X)) for X,c in q.items())
def graphS(q,allp,nb,E):
    tot=F(0);cache={}
    for X,c in q.items():
        if not c: continue
        best=None
        for m in range(1<<nb):
            side=lambda v:(m>>v)&1 if isinstance(v,int) else v in X
            s=sum(w for (u,v,w) in E if side(u)!=side(v))
            best=s if best is None or s<best else best
        tot+=c*best
    return tot
def addS(q,X,c): q[frozenset(X)]+=c
if __name__=='__main__':
    odd=[1,3,5,7,9]; n1=n2=0
    for a1 in odd:
     for a2 in odd:
      if a2>a1: continue
      for b in odd:
        if a1*a2*b>700: continue
        q,P,g=member([a1,a2],[b],sb3(a1,a2)); assert superbal(q,P),(a1,a2,b)
        # mirror
        qm,Pm,gm=member([b],[a1,a2],{('B0',):F(a2-a1,2),('B1',):F(a1-a2,2),('A0',):F(a1+a2,2)})
        ren={'A0':'B0','B0':'A0','B1':'A1'}
        qr=defaultdict(F)
        for X,c in qm.items(): qr[frozenset((ren[x],i) for x,i in X)]+=c
        assert canon(qr,P)==canon(q,P)
        w=dict.fromkeys(P,0)
        if a2==1 and a1>=3 and b>=3:
            w[('A0',0)]=(b+1)//2;w[('A1',0)]=(b-1)//2
            for j in range(b):w[('B0',j)]=1
            v=star(q,P,w);assert v==F((a1-1)*(1-b),2)<0;n1+=1
            SA,Sb,SC=[min(sum(w[p] for p in g[x]),sum(w.values())-sum(w[p] for p in g[x])) for x in('A0','A1','B0')]
            assert (Sb+SC-SA,SA+SC-Sb,SA+Sb-SC)==(b-1,b+1,0)
        if a1>a2>=3:
            w[('A0',0)]=(a2+1)//2;w[('B0',0)]=(a2-1)//2
            for j in range(a2):w[('A1',j)]=1
            v=star(q,P,w);assert v==-F((a2-1)*(a1-a2),2)<0;n2+=1
        if a1==a2:   # sum of toric identities
            s=defaultdict(F)
            for sh in range(a1):
              t,TP,_=member([a1],[b],{('A0',):1})
              for X,c in t.items():
                Y=set()
                for x,i in X: Y|= {('A0',i),('A1',(i+sh)%a1)} if x=='A0' else {('B0',i)}
                s[frozenset(Y)]+=c
            assert canon(s,P)==canon(q,P)
    print('superbalance+mirror ok; star1',n1,'star2',n2)
    def split_toric(al,b):   # toric (al;b) with party 'b' merged into a_0
        t,_,_=member([al],[b],{('A0',):1}); s=defaultdict(F)
        for X,c in t.items(): s[X|{('A1',0)} if ('A0',0) in X else X]+=c
        return s
    for al in range(1,22,2):
        q,P,g=member([al,1],[1],sb3(al,1)); s=split_toric(al,1);k=(al-1)//2;n=0
        for i in range(al):
            J=run('A0',al,i,k)
            if ('A0',0) in J:
                I=g['A0']-J;B=g['A1'];n+=1
                for X,c in((I|J,1),(I|B,1),(J|B,1),(I,-1),(J,-1),(B,-1),(I|J|B,-1)):s[X]+=c
        assert n==k and canon(s,P)==canon(q,P)
    print('(al,1;1)=cyclic+k MMI for al<=21')
    for al in odd:
     for b in odd:
        q,P,g=member([al,1],[b],{('B0',):1});s=split_toric(al,b);k=(al-1)//2;n=0
        for i in range(al):
          J=run('A0',al,i,k)
          if ('A0',0) in J:
            I=g['A0']-J;B=g['A1']
            for j in range(b):
              cm=run('B0',b,j,(b-1)//2);cp=run('B0',b,j,(b+1)//2);n+=1
              for X,c in((I|B|cm,1),(I|cm,-1),(I|cp,1),(I|B|cp,-1)):s[X]+=c
        assert canon(s,P)==canon(q,P) and n==k*b
        # equals superbalanced + k(Sb+SC-SA)
        x=member([al,1],[b],{('A0',):-k+k,('A1',):k-k,('B0',):k+1-k})[0]
        assert canon(x,P)==canon(q,P)
    print('purifier-in-A at t=(al-1)/2 = toric + SSAs ok')
    # t<0 killed by a single b-c (resp a-b, a-c) edge; Q vanishes there
    for m in [(3,1,3),(3,1,1),(5,3,3)]:
        q,P,g=member([m[0],m[1]],[m[2]],sb3(m[0],m[1]))
        for x,y in itertools.combinations(sorted(P),2):
            w=dict.fromkeys(P,0);w[x]=w[y]=1;assert star(q,P,w)==0
    # sanity: random 3-bulk-vertex graphs
    random.seed(5)
    def rnd(q,P,T):
        q={k:v for k,v in canon(q,P).items()};mn=10**9
        for _ in range(T):
            nb=random.choice([1,2,3]);V=sorted(P);E=[]
            for v in V:
                for u in range(nb):
                    if random.random()<.6:E.append((v,u,random.randint(1,4)))
            for u,v in itertools.combinations(range(nb),2):E.append((u,v,random.randint(0,5)))
            mn=min(mn,graphS(q,P,nb,E))
        return mn
    for m in [(3,1,1),(5,1,1),(7,1,1),(3,3,1),(3,3,3)]:
        q,P,_=member([m[0],m[1]],[m[2]],sb3(m[0],m[1]));print('true',m,'min on random graphs',rnd(q,P,600))
    q,P,_=member([3,1],[3],{('B0',):1});print('balanced purA (3,1;3) t=1',rnd(q,P,600))
    # more groups: deletion
    def dele(q,G):
        r=defaultdict(F)
        for X,c in q.items(): r[frozenset(p for p in X if p[0]!=G)]+=c
        return r
