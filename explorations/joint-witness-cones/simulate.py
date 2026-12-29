"""Blind P43 check, by OpenAI Codex.

This tests whether a history-dependent graph has a detectable fresh-probe
signature, and whether fixed gated routing could reproduce that signature.
One unequal public joint distribution would reject the proposed imitation.
Only inputs in blind.txt are used. All probability arithmetic is rational
until taking the square roots in the last section.
"""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
getcontext().prec = 50

base = {e for k in (0,5) for e in combinations(range(k,k+5),2)}
U = (base - {(1,2),(6,7)}) | {(1,6),(2,7)}
V = (U - {(0,3),(6,8)}) | {(0,8),(3,6)}
edges = [U,V]
physical = U | V
def adj(E,n):
    return [set(b if a == i else a for a,b in E if i in (a,b)) for i in range(n)]
A = [adj(E,10) for E in edges]
assert all(len(x)==4 for G in A for x in G)
# Fixed wires for all public readers and carriers. Each switchable wire
# conducts if its selected graph is active.
B = [adj({e for e in physical if (e in U and e in V)
          or (e in U and not state) or (e in V and state)},10) for state in (0,1)]
def mask(S):
    return sum(1<<i for i in S)
def read(G,b):
    return tuple(int(b & mask(G[i] | {i}) == 0) for i in (0,5))
def flood(G):
    nodes = {0}
    for _ in range(2):
        nodes.update(set().union(*(G[i] for i in nodes)))
    return mask(nodes)
def walk(G):
    return Counter(1<<k for j in G[0] for k in G[j])
def banks(G,swap):
    dist=Counter()
    for w, count in walk(G).items():
        key = (w,flood(G)) if swap else (flood(G),w)
        dist[key]+=F(count,16)
    return dist
def checkLP(G,R,w,y):
    sets = [G[i]|{i} for i in R]
    assert min(w+y)>=0
    assert all(sum(t for t,S in zip(w,sets) if j in S)<=1 for j in range(len(G)))
    assert all(sum(y[j] for j in S)>=1 for S in sets)
    assert sum(w)==sum(y)
    return sum(w)
names='UV'
common=[]
for s,G in enumerate(A):
    H=B[s]
    table=[read(G,b) for b in range(1024)]
    assert table == [read(H,b) for b in range(1024)]
    # Check joint mask laws, including both bank assignments and one-step calibration.
    assert all(banks(G,rev)==banks(H,rev) for rev in (0,1))
    assert G[0]==H[0]
    assert sum(walk(G).values())==16
    print(names[s], 'cones', [sorted(G[i]|{i}) for i in (0,5)], 'miss counts', Counter(table))
    print('AX=AY mask',f'{flood(G):010b}','size',flood(G).bit_count(),
          'BX neighbours',sorted(G[0]),'BY counts',{w.bit_length()-1:c for w,c in walk(G).items()})
    print('Public routing laws equal. Tap 03 direct/fixed', int((0,3) in edges[s]),int((0,3) in physical))
    common.append(table)
    dual=[F(0)]*10
    overlap = (G[0]|{0}) & (G[5]|{5})
    if overlap:
        dual[min(overlap)] = F(1)
        primal=[F(1,2)]*2
    else:
        dual[0]=dual[5]=F(1)
        primal=[F(1)]*2
    print('LP',checkLP(G,[0,5],primal,dual),'w',*primal,'y',*dual)

def both_calls(table):
    # Distinct path labels only intersect when both readings are erased.
    counts=[0,0]
    for (a,b),(_,d) in product(table, repeat=2):
        counts[0]+=a*b
        counts[1]+=a*d
    return tuple(F(c,len(table)**2) for c in counts)
private=[[(int(x==0),int(y==0)) for x,y in product(range(32),repeat=2)]]*2
for model,tables in [('sites',common),('private',private)]:
    hits=[both_calls(t) for t in tables]
    fresh=[h[0] for h in hits]
    metrics=[[1,0], fresh, [flood(G).bit_count() for G in A], [F(walk(G)[1<<5],16) for G in A],
             [1,0],[1,1]]
    print(model,'state affinities (joint,split)', hits)
    for lock in (False,True):
        rows=[]
        for i,policy in enumerate(['joint','split']):
            trigger=[h[i] for h in hits]
            toggle=[F(0) if lock else t for t in trigger]
            kernels=[[1-toggle[0],toggle[0]],[toggle[1],1-toggle[1]]]
            def moments(probs):
                return [sum(p*m for p,m in zip(probs,M)) for M in metrics]
            initial=[moments(k) for k in kernels]
            avg=[(a+b)/2 for a,b in zip(*initial)]
            rows.append([*initial,avg])
            print(model,'locked' if lock else 'open',policy,
                  'affinity',sum(trigger)/2,'toggle U,V,mean',*toggle,sum(toggle)/2,
                  'fresh given initial U,V,mean',initial[0][1],initial[1][1],avg[1],
                  'pU,size,hit',avg[0],avg[2],avg[3])
            for change in (0,1):
                mass=[kernels[s][s^change] for s in (0,1)]
                if sum(mass):
                    print('    fresh given toggle =',change, sum(mass[s]*fresh[s^change] for s in (0,1))/sum(mass))
        for key,a,b in zip(('U','V','mean'),*rows):
            print('    joint minus split',key,'pU,fresh,size,hit,tap03 direct,fixed',*[x-y for x,y in zip(a,b)])
print('Per pair directed slots',2*80,'latches',2*30,'two stored masks',2*10,
      'random bits active or all',4,40)
octa=adj({(a,b) for a,b in combinations(range(6),2) if b-a!=3},6)
print('Octahedral LP, primal and dual all 1/5',checkLP(octa,range(6),[F(1,5)]*6,[F(1,5)]*6))
print('all-six affinity',F(sum(all(b&mask(octa[i]|{i})==0 for i in range(6)) for b in range(64)),64))

def guesses(i,f,copy=False):
    law=Counter()
    n=1 if copy else 4
    for orient in product((-1,1),repeat=n):
        p=F(1,2)
        for a,b in zip(orient,orient[1:]):
            p *= (a==b)*(1-f)+f/2
        for mistakes in product((0,1),repeat=n):
            guesses=tuple((i+m*d)%5 for m,d in zip(mistakes,orient))
            law[guesses*4 if copy else guesses]+=p*F(3**(n-sum(mistakes)),4**n)
    assert sum(law.values())==1
    return law
for f in [F(0),F(1,2),F(1),None]:
    L=[guesses(i,F(0) if f is None else f,f is None) for i in range(3)]
    for i in (1,2):
        parts=Counter(L[0][k]*L[i][k] for k in L[0] if L[0][k]*L[i][k])
        bc=sum(n*(D(v.numerator)/D(v.denominator)).sqrt() for v,n in parts.items())
        print('copy' if f is None else 'refresh '+str(f),'0 vs',i,bc,'=', ' + '.join(f'{n} sqrt({v})' for v,n in parts.items()))
