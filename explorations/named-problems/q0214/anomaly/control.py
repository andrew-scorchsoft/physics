"""Is evenness special to R-symmetric loci? Count on loci where one vector f of I is right-moving, with no R-symmetry required."""
from loci import *
import sys
s=Setup(*FR['5d-111p']); L=dict(enumerate(s.lifts())); I=s.Ibasis(); Qm=sp.Matrix(s.Q.tolist()); fs={}
for w in itertools.product(range(-2,3),repeat=3):
    v=sum((sp.Matrix(list(I[a]))*w[a] for a in range(3)),sp.zeros(s.N,1))
    if any(w) and next(x for x in w if x)>0 and math.gcd(*w)==1:
        n=(v.T*Qm*v)[0]
        if n<0: fs[w]=(int(n),[F(int(x.p),int(x.q)) for x in v])
for t in map(int,sys.argv[1:]):
    c=Counter()
    for w,(n,f) in sorted(fs.items(),key=lambda x:-x[1][0])[:14]:
        d=full(s,L[t][1],L[t][2],[f]); V=5+sum(v[0] for v in d.values()); H=sum(v[1] for v in d.values()); c[n,V,H]+=1
    print('lift',t,'(norm of f, nV, nH): number of loci',dict(c),flush=True)
