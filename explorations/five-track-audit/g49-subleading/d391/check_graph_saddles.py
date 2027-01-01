#!/usr/bin/env python3
"""Exact rational finite graph checks for the charge-one theta saddle theorem."""
import itertools as it
import numpy as np

# Orient each edge as listed, including loops and parallel edges. Build a
# fundamental integral basis with one unique chord coordinate per column.
def basis(V, E):
    parent=list(range(V)); tree=[[] for _ in range(V)]; chords=[]
    def find(x):
        while parent[x]!=x: x=parent[x]
        return x
    for i,(a,b) in enumerate(E):
        if find(a)!=find(b):
            parent[find(a)]=find(b)
            tree[a].append((b,i,1));tree[b].append((a,i,-1))
        else: chords.append(i)
    assert len({find(x) for x in range(V)})==1
    C=np.zeros((len(E),len(chords)),dtype=np.int64)
    def path(u,v,prev=None):
        if u==v: return []
        for w,i,s in tree[u]:
            if w==prev: continue
            P=path(w,v,u)
            if P is not None: return [(i,s)]+P
        return None
    for j,i in enumerate(chords):
        a,b=E[i];C[i,j]=1
        for e,s in path(b,a): C[e,j]=s
    B=np.zeros((V,len(E)),dtype=np.int64)
    for i,(a,b) in enumerate(E): B[a,i]-=1; B[b,i]+=1
    assert not np.any(B@C)
    return C

# Independent graph-geometric recognition: unit cycle iff the nonzero flow
# has one incoming and outgoing edge at every occupied vertex, connected.
# It is standalone iff every component of the off-cycle graph meets it in
# <=1 vertex (a path between distinct vertices would overlap a proper arc).
def standalone(V,E,f):
    if not any(f) or any(abs(x)>1 for x in f): return False
    support={i for i,x in enumerate(f) if x}
    incoming=[0]*V;outgoing=[0]*V;on=[[] for _ in range(V)]
    roots=set()
    for i in support:
        a,b=E[i]
        if f[i]<0:a,b=b,a
        outgoing[a]+=1;incoming[b]+=1;on[a].append(b);on[b].append(a);roots|={a,b}
    if any(incoming[v]!=1 or outgoing[v]!=1 for v in roots):return False
    def component(adj,v):
        seen={v};stack=[v]
        while stack:
            for w in adj[stack.pop()]:
                if w not in seen:seen.add(w);stack.append(w)
        return seen
    if component(on,next(iter(roots)))!=roots:return False
    off=[[] for _ in range(V)]
    for i,(a,b) in enumerate(E):
        if i not in support: off[a].append(b);off[b].append(a)
    return all(len(component(off,v)&roots)==1 for v in roots)

# Independent exact circle-map degree at integral-period saddles. All vertex
# images are multiples of 1/den, so sample the midpoints of these target arcs.
def circle_degree(V,E,f,weights,den):
    phases=[None]*V;phases[0]=0;stack=[0];adj=[[] for _ in range(V)]
    for (a,b),w,x in zip(E,weights,f):
        step=int(w*x);adj[a].append((b,step));adj[b].append((a,-step))
    while stack:
        a=stack.pop()
        for b,step in adj[a]:
            val=(phases[a]+step)%den
            if phases[b] is None:phases[b]=val;stack.append(b)
            else:assert phases[b]==val
    energy=int(np.dot(weights*f,f));assert energy%den==0;k=energy//den
    for j in range(den):
        r=2*j+1;degree=0
        for (a,b),w,x in zip(E,weights,f):
            lo,hi=sorted((2*phases[a],2*(phases[a]+int(w*x))))
            # Number of points r+2*den*i in the lifted open interval.
            count=(hi-r)//(2*den)-(lo-r)//(2*den)
            degree+=abs(int(x))*count
        assert degree==k
    assert all(abs(int(x))<=k for x in f)

# Exhaust all connected simple graphs through 4 vertices, plus multigraphs,
# tadpoles and a 3-loop graph. Independently scan rational metric vectors,
# enumerate all charge-one integer flows for these metrics, compare with
# standalone cycle recognition and independently construct converse weights.
graphs=[]
for V in range(2,5):
    edges=list(it.combinations(range(V),2))
    for n in range(V-1,len(edges)+1):
        for E in it.combinations(edges,n):
            try: C=basis(V,E)
            except AssertionError:continue
            if C.shape[1]:graphs.append((V,E,C))
for V,E in [(2,[(0,1),(0,1),(1,0)]),(1,[(0,0),(0,0),(0,0)]),(2,[(0,1),(0,0),(1,1)]),(3,[(0,1),(1,2),(2,0),(0,0)]),(4,[(0,1),(1,2),(2,0),(2,3),(3,2)]),(4,[(0,1),(1,2),(2,0),(0,3),(3,1),(2,3)])]:
    graphs.append((V,E,basis(V,E)))
num=hits=converse=0
for V,E,C in graphs:
    L=C.shape[1]
    for n in it.product(range(-2,3),repeat=L):
        if not any(n):continue
        n=np.asarray(n,dtype=np.int64);f=C@n
        good=standalone(V,E,f)
        if good:
            # Choose equal positive lengths summing to 1 on the charged cycle;
            # off-cycle any positive values. Exact integer d.
            den=int(np.sum(np.abs(f)));weights=np.where(f,1,den)
            d=C.T@(weights*f)
            assert int(n@d)==den and np.all(d%den==0)
            converse+=1
        # Every positive weight here is >= 1/4. If charge=1 then
        # ||f||²<=4 and chord coordinates lie in [-2,2], so exhaustive.
        if int(f@f)>4:continue
        for weights in it.product((1,2,3,4),repeat=len(E)):
            w=np.array(weights,dtype=np.int64)
            if int((w*f)@f)!=4:continue
            num+=1;d=C.T@(w*f)
            if np.all(d%4==0):
                hits+=1;assert good,(V,E,n,w,d);circle_degree(V,E,f,w,4)
# Exact theta charge-two interior: route rows e1,e2,e1+e2.
C=np.array([[1,0],[0,1],[1,1]],dtype=np.int64);n=np.array([1,1]);w=np.array([2,2,1]);d=C.T@(w*(C@n));assert np.array_equal(d,[4,4]);assert n@d==8
print(f'{len(graphs)} connected cyclic graphs; {num} exact charge-one energy candidates; {hits} integral saddles; {converse} standalone cycle converse constructions. All checked.')
