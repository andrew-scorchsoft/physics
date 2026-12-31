"""Independent BRY trace/face side sign audit via dart permutations."""
from itertools import product
from collections import Counter

def cyclic(w):
    return min(w[i:]+w[:i] for i in range(len(w))) if w else ()
def parity(p):
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))

def enumerate_darts(chains):
    # Do not identify U-V edge by target pair: each internal edge has
    # distinct darts even in a path with no external insertion.
    rot={0:[],5:[]}; rev={}; tails={}; labels={}
    def edge(u,v):
        a=len(rev); b=a+1
        rev[a]=b;rev[b]=a;tails[a]=u;tails[b]=v
        return a,b
    for legs in chains:
        path=(0,)+legs+(5,)
        ep=[edge(u,v) for u,v in zip(path,path[1:])]
        rot[0].append(ep[0][0]);rot[5].append(ep[-1][1])
        for k,v in enumerate(legs):
            e,l=edge(v,100+v)
            rot[v]=[ep[k][1],e,ep[k+1][0]]
            rot[100+v]=[l];labels[e]=v
    rot[5].reverse()
    vertices=[0,5,1,2,3,4]
    data=Counter(); tang=Counter(); multiplicity=Counter()
    for flips in product((False,True),repeat=6):
        rr={v:(w[::-1] if v in vertices and flips[vertices.index(v)] else w)
            for v,w in rot.items()}
        # sigma is rotation at vertices, alpha interchanges half-edges.
        sigma={w[i]:w[(i+1)%len(w)] for w in rr.values() for i in range(len(w))}
        f={d:sigma[rev[d]] for d in rev}
        seen=set(); words=[]
        for d in f:
            if d in seen:continue
            w=[];z=d
            while z not in seen:
                seen.add(z)
                if z in labels:w.append(labels[z])
                z=f[z]
            words.append(cyclic(tuple(w)))
        key=tuple(sorted(words))
        # Exact cubic color coordinate orientation (trace order).
        coeff=1
        for v in vertices:
            coeff*=parity([rot[v].index(d) for d in rr[v]])
        # Actual oriented face, enters attachment from left end or right.
        side=1
        for v in range(1,5):
            prev,leaf,nxt=rot[v]
            left=f[rev[prev]]==leaf
            right=f[rev[nxt]]==leaf
            assert left != right
            side*=1 if left else -1
        assert coeff==(1 if len(words)==3 else -1)*side
        data[key]+=coeff;tang[key]+=side;multiplicity[key]+=1
    return data,tang,multiplicity

P=((1,2),(4,3),())
p,side,mult=enumerate_darts(P)
assert (p[((),(),(1,2,3,4))],side[((),(),(1,2,3,4))],mult[((),(),(1,2,3,4))])==(1,1,1)
assert (p[((1,2,3,4),)],side[((1,2,3,4),)],mult[((1,2,3,4),)])==(2,-2,6)
assert p[((),(1,2),(3,4))]==6
for w in [(1,2,3,4),(1,2,4,3),(1,3,4,2),(1,4,3,2)]: assert p[(w,)]==2
for w in [(1,3,2,4),(1,4,2,3)]: assert p[(w,)]==-4
# Independent source check for the crossed double box. Its graph color
# convention is the opposite reference to BRY Eq. 14; this is not a
# second proof of same universal compact normalization.
NP=((2,),(1,),(4,3))
n,nside,nmult=enumerate_darts(NP)
assert not any(c for k,c in n.items() if len(k)==3 and sum(len(w)==4 for w in k)==1)
assert [-n[k] for k in [((),(1,2),(3,4)),((),(1,3),(2,4)),((),(1,4),(2,3))]]==[4,-2,-2]
assert all(n[(w,)]==-v for (w,),v in [(k,v) for k,v in p.items() if len(k)==1])
print("Independent dart rotations: BRY P 1234: LC color +1/side +1; SC color +2/side −2 (6 allocations). Double traces and NP conventions checked.")
