# exact cover check. Rebuilds the bisection tree from [0,1]^2 with Fractions; every leaf must be reached and used once.
import sys,glob
from fractions import Fraction as F
from collections import Counter
d=sys.argv[1]; L={}; bad=0; ends=Counter(); l10=0; tm=0
for f in glob.glob(d+'/leaf_*.txt'):
    for line in open(f):
        w=line.split(); k=tuple(F(float(x)) for x in w[1:5])
        if w[0]!='C': bad+=1; continue
        assert k not in L; L[k]=0; ends[w[5]]+=1; tm=max(tm,float(w[6])); l10+=int(w[7])
# generic: sweep. all corners are dyadic; check that cells are non-overlapping and areas add up to 1.
area=sum((k[1]-k[0])*(k[3]-k[2]) for k in L)
assert all(0<=k[0]<k[1]<=1 and 0<=k[2]<k[3]<=1 for k in L)
def cov(s0,s1,h0,h1,cells,depth=0): # recursive guillotine check, no assumption on program's order of splits
    if (s0,s1,h0,h1) in L:
        L[(s0,s1,h0,h1)]+=1; assert len(cells)==1,(s0,s1,h0,h1); return
    assert cells and depth<80,('hole',float(s0),float(s1),float(h0),float(h1))
    m=(s0+s1)/2
    if all(k[1]<=m or k[0]>=m for k in cells):
        cov(s0,m,h0,h1,[k for k in cells if k[1]<=m],depth+1); cov(m,s1,h0,h1,[k for k in cells if k[0]>=m],depth+1); return
    m=(h0+h1)/2; assert all(k[3]<=m or k[2]>=m for k in cells),'overlap'
    cov(s0,s1,h0,m,[k for k in cells if k[3]<=m],depth+1); cov(s0,s1,m,h1,[k for k in cells if k[2]>=m],depth+1)
cov(F(0),F(1),F(0),F(1),list(L))
assert all(v==1 for v in L.values())
print('cells',len(L),'failed',bad,'area',area,'ends',dict(ends),'latest end x-ln r0',tm,'lemma10_too',l10); print('COVER COMPLETE' if area==1 and bad==0 else 'INCOMPLETE')
