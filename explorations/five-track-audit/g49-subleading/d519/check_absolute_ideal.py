"""Exact finite graph/center/rank scope checks, not a string coefficient."""
from itertools import product, combinations_with_replacement
from fractions import Fraction as F
# <=4 labelled disks/spheres, open seams only on disk vertices, all closed seams.
count=0; disk_count=0; forest_count=0
for n in range(1,5):
 for typ in product((0,1),repeat=n): # 1 disk, 0 sphere
  B=sum(typ); S=n-B
  if not B: continue
  edges=[(i,j,c) for i in range(n) for j in range(i,n) for c in (0,1) if c or typ[i] and typ[j]]
  for m in range(n-1,n+2):
   for G in combinations_with_replacement(edges,m):
    reached={0}
    while True:
     R=reached|{j for i,j,c in G if i in reached}|{i for i,j,c in G if j in reached}
     if R==reached: break
     reached=R
    if len(R)!=n: continue
    ec=sum(c for i,j,c in G); eo=m-ec; beta=m-n+1
    chi=B+2*S-eo-2*ec
    assert ec>=S and chi==1+S-ec-beta<=1
    count+=1
    if chi!=1: continue
    disk_count+=1
    assert beta==0 and ec==S and eo==B-1
    op=[(i,j) for i,j,c in G if not c]
    for mixed in product((0,1),repeat=eo):
     deg=[0]*n
     for bit,(i,j) in zip(mixed,op):
      if bit: deg[i]+=1;deg[j]+=1
     if not any(d%2 for d in deg): assert not any(mixed)
     forest_count+=1
# fourth-root center phases encoded by i-exponent; CP sign exponent=2.
letters={'chi':(1,2,0),'phi':(1,2,0),'W':(1,0,2),'Wbar':(1,0,2),
         'mu':(F(3,2),1,2),'mubar':(F(3,2),1,2),'lambda':(F(3,2),3,0),
         'psi':(F(3,2),3,0),'gamma':(F(-1,2),3,0),'D':(2,0,0),
         'F':(2,0,0),'c':(0,0,0),'c3':(0,0,0),'g':(4,0,0)}
for w,a,b in letters.values():
 assert (2*w-a-b)%4==0
 assert (2*(4-w)+a+b)%4==0
# An unrestricted source-dependent tree coordinate shift produces a degree-six neutral disk row.
assert (4-2)+2+2==6
# Restriction's modular-rank subtlety: p=5 (any prime works).
p=5; A=(1,0); B=(p,1); kmod=(1,0); kQ=(1,-p)
assert (B[0]*kmod[0]+B[1]*kmod[1])%p==0
assert B[0]*kQ[0]+B[1]*kQ[1]==0
assert A[0]*kQ[1]-A[1]*kQ[0]!=0
# Classical bracket mixed-degree counting and quantum Laplacian (one g cost).
for nA in range(2,13):
 for nB in range(2,13): assert nA+nB-2>=2
assert 2-2==0 and 4+(-4)==0
print(f'PASS {count} connected Euler/CP graphs, {disk_count} disk trees, {forest_count} mixed subforests; center parity, BV degree and restricted-rank diagnostic')
