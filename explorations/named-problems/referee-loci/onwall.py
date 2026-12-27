# Points inside the symmetric walls: extra massless charges there keep Q8_R, so parity must hold at each of them too.
from t3 import *
M=Model(*file21)
for nm,v in (('e4',(0,0,0,1)),('a',(1,-1,-1,1)),('b',(-1,1,1,1))):
    a=np.array([F(0)]*6+[F(t) for t in v],dtype=object); comp=comp_of([refl(a)]); c=Counter(); ex={}
    # reduced basis of the 2-dim lattice in a small box of I coordinates
    pts=[]
    for w in itertools.product(range(-9,10),repeat=3):
        if w<=(0,0,0) or math.gcd(*w)!=1: continue
        f=sum((x*y for x,y in zip(w,I0)),0*a)
        if f.dot(et).dot(a)==0 and nrm(f)>0: pts.append((nrm(f),w,f))
    pts.sort(key=lambda t:(t[0],t[1]))
    for n,w,f in pts:
        V,H,_,h=M.count([f]); fix=sum(k for s in ('-1','i','j','k') for q,k in h[s].items() if np.array(q,dtype=object).dot(et).dot(a)==0)
        c[(V,H,'charges orthogonal to a carry half-hypers',fix)]+=1
        assert (V+H)%2==0,(nm,w)
    print(nm,'points on wall',len(pts),dict(c),flush=True)
