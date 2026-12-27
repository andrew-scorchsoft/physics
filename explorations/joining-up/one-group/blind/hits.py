import hispin,itertools,time
from hispin import *
r2=np.random.default_rng(11); bad=[];n3=0;t=time.time()
keys=[(1,0,k) for k in nm]+[(2,1,k) for k in nm]+[(3,0,k) for k in nm]
AA={'1':0,'5':1,'5b':-1,'10':1,'10b':-1}
seen=set(); tot=0
while time.time()-t<100:
    m=tuple(int(x) for x in (r2.integers(0,3,15)*(r2.random(15)<0.5)))
    if m in seen or not any(m[5:]) : continue
    A=[sum(AA[keys[i][2]]*m[i] for i in range(5*s,5*s+5)) for s in range(3)]
    if not any(A): continue     # only colour-anomalous per-spin content is of interest
    seen.add(m); tot+=1
    r=check({k:a for k,a in zip(keys,m) if a})
    if r==3: bad.append((m,A)); print(m,A,flush=True)
print("tested with colour-anomalous content",tot,"passing all local tests",len(bad))
