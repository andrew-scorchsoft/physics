# Phase 2: independent tests of the lemma's P0, P1 and D-facts on random patterns; tie case; claim z^8=1.
import numpy as np, itertools, math
from math import pi
from p1_threelayer import h,fs
from p1_climb_core import M
rng=np.random.default_rng(3)
def D(ty,c,sg,gm):
    best=1e9
    for A in range(2**c):
        N=sum(bin(t&~A).count('1')!=1 for t in ty); best=min(best,sg*bin(A).count('1')+gm*N)
    return best
def setup(s,z,f):
    H=np.array([abs((1+z)**u+sum(math.comb(u,t)*z**t*(f[t]-1) for t in range(4))) for u in range(12*s)])
    lo=math.log(H[s+1]/H[s]); hi=math.log(H[s]/H[s-1]); mu=(lo+hi)/2
    lam=(H*np.exp(-mu*np.arange(12*s))).max(); ok=int((H*np.exp(-mu*np.arange(12*s))).argmax())==s
    return mu,lam,ok
for be in (pi/3,1.25,1.4,1.7):
    z=np.exp(-2j*be); f=fs(z,1+z)
    for s in (12,20,32,48):
        mu,lam,ok=setup(s,z,f); sg=math.log(s); gm=1/s; w0=0; w1=0; facts=True
        for tr in range(1500):
            c=int(rng.integers(1,5)); b=int(rng.integers(1,2*s*c+1)); p=rng.dirichlet(np.ones(2**c)*rng.choice([.05,.3,1])); 
            if rng.random()<.5:
                p=np.zeros(2**c); p[[1<<y for y in range(c)]]=1/c; k=int(rng.integers(0,6)); ty=list(rng.choice(2**c,size=max(b-k,0),p=p))+list(rng.integers(0,2**c,size=min(k,b)))
            else: ty=list(rng.choice(2**c,size=b,p=p))
            ty=[int(t) for t in ty]; b=len(ty); d=D(ty,c,sg,gm)
            y=int(rng.integers(c)); wrong=sum(1 for t in ty if t>>y&1 and bin(t).count('1')!=1)
            Bp=[t for t in ty if not t>>y&1]
            facts&= d<=sg+D([t&~(1<<y) for t in ty],c,sg,gm)+1e-9 
            facts&= d<=gm*wrong+ min(sg*bin(A).count('1')+gm*sum(bin(t&~A).count('1')!=1 for t in Bp) for A in range(2**c) if not A>>y&1)+1e-9
            base=lam**c*math.exp(mu*b-d)
            w0=max(w0,abs(M(ty,c,z,[f]*c))/base)
            o=[int(rng.integers(0,4)) for _ in range(c)]
            if any(o): w1=max(w1,s*abs(M(ty,c,z,[np.array([f[min(4,t+oy)] for t in range(5)]) for oy in o]))/base)
        print("beta %.3f s%d mu*s %.2f unique max at s:%s  max P0 ratio %.3f  implied C' %.2f  D-facts %s"%(be,s,mu*s,ok,w0,w1,facts),flush=True)
