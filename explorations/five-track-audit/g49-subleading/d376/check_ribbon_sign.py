import itertools,math
from collections import Counter
# Core with 2 trivalent vertices, 3 parallel internal edges
for i,j in itertools.product((0,1),repeat=2):
 order=[(1,2,3) if not p else (1,3,2) for p in (i,j)]
 p={(v,e):(1-v,order[1-v][(order[1-v].index(e)+1)%3]) for v in (0,1) for e in (1,2,3)}
 seen=set();F=0
 for e in p:
  if e in seen:continue
  F+=1; x=e
  while x not in seen:seen.add(x);x=p[x]
 assert (F,(-1)**(i+j))==((1,1) if i==j else (3,-1))
print('fixed theta core, opposite ribbon genus sign: exact')
# Four external adjoint attachments; sum vs fixed choices are distinct
coords={'A':(0,1),'B':(1,1),'C':(2,1),'D':(0,0),'E':(1,0),'F':(2,0),'1':(-1,2),'2':(3,2),'3':(3,-1),'4':(-1,-1)}
edges=['AB','BC','DE','EF','AD','BE','CF','A1','C2','F3','D4']
nb={a:[] for a in coords}
for a,b in edges:nb[a].append(b);nb[b].append(a)
for a in nb:nb[a].sort(key=lambda b: math.atan2(coords[b][1]-coords[a][1],coords[b][0]-coords[a][0]))
vs=[a for a in nb if len(nb[a])==3]
c=Counter()
for bits in itertools.product((0,1),repeat=len(vs)):
 r={a:list(reversed(ns)) if a in vs and bits[vs.index(a)] else ns for a,ns in nb.items()}
 perm={(u,v):(v,r[v][(r[v].index(u)+1)%len(r[v])]) for u,ns in r.items() for v in ns}
 seen=set();F=0
 for e in perm:
  if e in seen:continue
  F+=1;x=e
  while x not in seen:seen.add(x);x=perm[x]
 c[F,(-1)**sum(bits)]+=1
assert c=={(3,1):16,(3,-1):16,(1,1):16,(1,-1):16}
print('whole U(1) double-box leading decoupling per topology:',dict(c))
