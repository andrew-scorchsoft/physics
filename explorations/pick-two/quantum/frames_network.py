"""A finite-valence network with exact symmetry under a dense set of boosts and shifts (PROOF.md, section 5).
A node is an event that carries a frame: (a, L). Links go (a, L) -> (a + L e0, L s), s in {1, Rz, Rx, B}.
B is a boost to speed 3/5; Rz, Rx are quarter turns. All arithmetic is exact."""
from fractions import Fraction as F
import math
I=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
Rz=((1,0,0,0),(0,0,-1,0),(0,1,0,0),(0,0,0,1)); Rx=((1,0,0,0),(0,1,0,0),(0,0,0,-1),(0,0,1,0))
B=((F(5,4),F(3,4),0,0),(F(3,4),F(5,4),0,0),(0,0,1,0),(0,0,0,1))
def mul(A,C): return tuple(tuple(sum(A[i][k]*C[k][j] for k in range(4)) for j in range(4)) for i in range(4))
S=[I,Rz,Rx,B]
start=((0,0,0,0),I); level={start}; seen={start}; indeg={}
print("steps, nodes at that step, all nodes, distinct events, ratio")
prev=1
for n in range(1,11):
    new=set()
    for a,L in level:
        b=tuple(a[i]+L[i][0] for i in range(4))
        for s in S:
            w=(b,mul(L,s)); indeg.setdefault(w,set()).add((a,L)); new.add(w)
    # n steps take time >= n in every frame, so there are no closed loops and only finitely many paths between two events
    assert all(b[0]>=n and b[0]**2-b[1]**2-b[2]**2-b[3]**2>=n*n for b,_ in new)
    new-=seen                                     # the same node can be reached in 4 moving ticks or 5 resting ones
    seen|=new; level=new
    print(n,len(new),len(seen),len({a for a,_ in seen}),round(len(new)/prev,3)); prev=len(new)
print("most links into a node:",max(len(v) for v in indeg.values()))
# the symmetry: left multiplication by any group element maps links to links
g=(( F(5,4),F(3,4),0,0),mul(B,mul(Rz,B)))
def act(g,v): 
    a,L=v; return (tuple(g[0][i]+sum(g[1][i][k]*a[k] for k in range(4)) for i in range(4)),mul(g[1],L))
def out(v): 
    a,L=v; b=tuple(a[i]+L[i][0] for i in range(4)); return {(b,mul(L,s)) for s in S}
sample=list(seen)[:2000]
print("symmetry holds on 2000 nodes:",all({act(g,w) for w in out(v)}==out(act(g,v)) for v in sample))
import numpy as np
By=mul(mul(Rz,B),mul(Rz,mul(Rz,Rz)))
W=np.array(mul(By,B),float); P=np.linalg.svd(W); R=P[0]@P[2]      # polar decomposition: turn times boost
print("two boosts at right angles leave a turn with cosine",round((np.trace(R[1:,1:])-1)/2,12),"= 40/41 =",40/41,": rational, so the turn never repeats")
