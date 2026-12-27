"""Second-family stars: does any stable star beyond an unstable stretch beat 0.312583? Random layered matter with a large jump, whole sequence in
central pressure, stability from the zero-frequency mode. Also the size of C at every stable star against the claim."""
import numpy as np
from star import star
rng=np.random.default_rng(5); top=0; second=0; topsec=0; n=0
for _ in range(1500):
    m=int(rng.integers(2,5)); P=np.r_[0,np.sort(10**rng.uniform(-3,1,m))]; J=np.r_[1,rng.exponential(1.,m)*rng.choice([0,1,3,10],m)]; S=np.where(rng.random(m+1)<.6,0,rng.exponential(2.,m+1))
    prev=[]
    for pc in np.geomspace(2e-3,200,140):
        i=int((P<pc).sum()); o=star(np.r_[P[:i],pc]/pc,J[:i]/pc,S[:i],3.,3)
        if o is None: break
        ok=o['dN']>0 and o['nodes']==0; prev.append(ok)
        if ok:
            n+=1; top=max(top,o['C'])
            if False in prev: topsec=max(topsec,o['C']); second+=1
print('stable stars',n,'most compact %.5f'%top,'| of which on a second branch',second,'most compact %.5f'%topsec)
