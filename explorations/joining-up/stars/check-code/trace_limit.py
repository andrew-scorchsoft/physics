"""Greatest compactness at the heaviest star when p <= e/3 everywhere and sound is at most light speed: the README's candidate, then a random search over layered self-bound matter."""
import numpy as np
from stars import *
def cmax(P,E,C,lo=20,hi=3000,dh=.003):
    pc=np.geomspace(lo,hi,60); M,R,L=curve(P,E,C,pc,dh); i=np.nanargmax(M); 
    if i in(0,59): return np.nan
    pc=np.linspace(pc[i-1],pc[i+1],121); M,R,L=curve(P,E,C,pc,dh); i=M.argmax(); return 1.476625*M[i]/R[i]
P=np.array([1e-9,100.]);E=np.array([200.,300.]);C=np.array([1.,1/3]); print('candidate:',[round(cmax(P,E,C,dh=d),6) for d in(.01,.003,.001)],'claimed 0.312583')
rng=np.random.default_rng(1); best=0
def make(v):
    """layers from e=1 (p=0): slopes in [0,1], p capped at e/3"""
    p,e,Pp,Ee,Cc=1e-9,200.,[1e-9],[200.],[]
    for w,c in zip(v[:5],v[5:]):
        e2=e*np.exp(abs(w)); c=min(max(c,0),1); c=0 if c<1e-3 else c
        if c>1/3:
            eq=(p-c*e)/(1/3-c)
            if eq<e2:
                if eq>e: Cc.append(c);p+=c*(eq-e);e=eq;Pp.append(p);Ee.append(e)
                c=1/3
        Cc.append(c); p+=c*(e2-e); e=e2; Pp.append(p);Ee.append(e)
    Cc.append(1/3 if p>=.3333*e else min(1/3,1.)); return np.array(Pp),np.array(Ee),np.array(Cc)
for start in range(3):
    v=np.r_[rng.random(5)*.4,rng.random(5)]; f=cmax(*make(v),lo=5,dh=.02); f=0 if f!=f else f; s=.3
    for k in range(1500):
        w=v+s*rng.normal(size=10)*(rng.random(10)<.4)*np.r_[np.full(5,.4),np.ones(5)]; g=cmax(*make(w),lo=5,dh=.02)
        if g==g and g>f: v,f=w,g
        elif k%150==149: s*=.7
    print('search',start,'%.5f'%cmax(*make(v),lo=5))
