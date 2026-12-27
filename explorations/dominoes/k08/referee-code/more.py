import sys,itertools;sys.path.insert(0,sys.argv[1])
from chk import *
def solve(al,be):
    """superbalanced chi: particular + nullspace by exact elimination"""
    names=['A%d'%i for i in range(len(al))]+['B%d'%i for i in range(len(be))]
    o=names[-1]  # canonical: subsets not containing last group
    subs=[s for r in range(1,len(names)) for s in itertools.combinations(names[:-1],r)]
    q,P,g=member(al,be)
    rows=[]
    un={s:frozenset().union(*[g[x] for x in s]) for s in subs}
    ps=sorted(P);seen=set()
    for i,j in itertools.combinations(ps,2):
        row=tuple([F((i in un[s])!=(j in un[s])) for s in subs]+[sum(c for X,c in q.items() if (i in X)!=(j in X))])
        seen.add(row)
    M=[list(r) for r in seen];piv=[];r=0;n=len(subs)
    for c in range(n):
        k=next((k for k in range(r,len(M)) if M[k][c]),None)
        if k is None: continue
        M[r],M[k]=M[k],M[r];pv=M[r][c];M[r]=[x/pv for x in M[r]]
        for k in range(len(M)):
            if k!=r and M[k][c]: f=M[k][c];M[k]=[x-f*y for x,y in zip(M[k],M[r])]
        piv.append(c);r+=1
    assert all(row[n]==0 for row in M[r:]),'inconsistent'
    free=[c for c in range(n) if c not in piv]
    def sol(vals):
        x=[F(0)]*n
        for c,v in zip(free,vals):x[c]=F(v)
        for k,c in enumerate(piv):x[c]=M[k][n]-sum(M[k][f]*x[f] for f in free)
        return dict(zip(subs,x))
    return len(free),sol
def dele(q,P,G):
    r=defaultdict(F)
    for X,c in q.items(): r[frozenset(p for p in X if p[0]!=G)]+=c
    return r,frozenset(p for p in P if p[0]!=G)
for al,be,G,tgt in [((3,1,1),(3,),'A2',(3,1,3)),((3,1),(3,1),'B1',(3,1,3)),((3,3,1),(1,),'A2',(3,3,1)),((3,3,1),(1,),'A1',(3,1,1)),((5,3,3),(1,),'A2',(5,3,1)),((3,1,3),(3,),'A2',(3,1,3))]:
    nf,sol=solve(al,be)
    for v in (-3,0,1,F(5,2)):
        q,P,g=member(al,be,sol([v]*nf));assert superbal(q,P)
        d,DP=dele(q,P,G)
        t,TP,_=member(tgt[:2],tgt[2:],sb3(*tgt[:2]))
        ren=(lambda p:('A1',p[1]) if (G=='A1' and p[0]=='A2') else p)
        d={frozenset(ren(p) for p in X):c for X,c in d.items()}
        dd=defaultdict(F)
        for X,c in d.items():dd[X]+=c
        size=dict(zip(['A%d'%i for i in range(len(al))]+['B%d'%i for i in range(len(be))],al+be))[G]
        assert canon(dd,TP)=={k:size*x for k,x in canon(t,TP).items()}
    # delete the only beta group: everything cancels
    if len(be)==1:
        d,DP=dele(q,P,'B0');assert canon(d,DP)=={}
    print(al,be,'free',nf,'ok')
# U1 check: t copies
nf,sol=solve((3,3,1),(1,));print({k:str(v) for k,v in sol([0]).items()})
# scan small stars for balanced members, purifier B, tightest t
for a,b in [(3,3),(3,5),(5,3)]:
    q,P,g=member([a,1],[b],sb3(a,1));best=F(0)
    s={g['A0']:1,g['B0']:1,g['A1']:-1}
    # weights on a and c up to rotation, 0..2; b up to 4
    if a+b<=8:
      for wa in itertools.product(range(3),repeat=a):
       if wa[0]!=max(wa):continue
       for wc in itertools.product(range(3),repeat=b):
        if wc[0]!=max(wc):continue
        for wb in range(5 if a+b==6 else 3):
          w={('A0',i):x for i,x in enumerate(wa)};w.update({('B0',i):x for i,x in enumerate(wc)});w[('A1',0)]=wb
          x=star(q,P,w)
          if x<0:
            y=star(s,P,w)
            if y==0:print('dead',w)
            else:best=max(best,-x/y)
      print('purifier B',(a,1,b),'stars need t>=',best,'formula',F((a-1)*(b-1),2*(b+1)),flush=True)
