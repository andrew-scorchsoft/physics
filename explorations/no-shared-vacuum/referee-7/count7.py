"""Independent count for Step 3: every way 8 cyclic positions can share v<8 points.
Bound: R^D (root) * tree links O(1) * spare links R^-(D-2) * cycle pieces R^-D R^{(8-k)/3}.
Best bound over: spanning tree; one k-cycle + trees; for v=7, two closed walks at one point."""
from fractions import Fraction as Fr
import networkx as nx
from collections import Counter
def parts(n):
    def rec(i,a,m):
        if i==n: yield tuple(a); return
        for c in range(m+1): yield from rec(i+1,a+[c],max(m,c+1))
    yield from rec(0,[],0)
for D in (3,4,5,6,10):
    worst=None;num=0;c=Counter()
    for p in parts(8):
        v=max(p)+1
        if v==8: continue
        num+=1
        G=nx.Graph(); G.add_nodes_from(range(v))
        for i in range(8):
            if p[i]!=p[(i+1)%8]: G.add_edge(p[i],p[(i+1)%8])
        best=Fr(D-(D-2)*(9-v))
        for cyc in nx.simple_cycles(G):
            k=len(cyc)
            if k>=3: best=min(best,-Fr((D-2)*(8-v))+Fr(8-k,3))
        if v==7:
            i,j=[t for t in range(8) if p.count(p[t])==2]; k=j-i
            if 2<=k<=6: best=min(best,Fr(16-8,3)-D)
        c[best]+=1
        if worst is None or best>worst[0]: worst=(best,p)
    print(f"D={D}: {num} patterns, worst exponent {worst[0]} (8/3-D = {Fr(8,3)-D}) at {worst[1]}; all negative: {worst[0]<0}")
