# Phase 1, claim 3: hill-climb |M(G)| over graphs with c=4,5 bottoms, larger s, from random starts, to look for a rival to the balanced partition.
import numpy as np, itertools, math
from math import pi
from p1_threelayer import h,fs
rng=np.random.default_rng(7)
def M(types,c,z,f):
    A=np.zeros((5,)*c,complex); A[(0,)*c]=1
    for T in types:
        B=A
        for y in range(c):
            if T>>y&1:
                B=np.moveaxis(B,y,0); C=np.zeros_like(B); C[1:]=B[:-1]; C[4]+=B[4]; B=np.moveaxis(C,0,y)
        A=A+z*B
    for y in range(c): A=np.tensordot(A,f,axes=([0],[0]))
    return A
for c,ss in ((3,(8,12)),(4,(6,8))):
  for be in (pi/3,1.25,1.4,1.7,pi/2):
    z=np.exp(-2j*be); f=fs(z,1+z)
    for s in ss:
        b=s*c; hh=abs(h(s,z,f))**c; best=[]
        for tr in range(6):
            p=rng.dirichlet(np.ones(2**c)*.3); ty=list(rng.choice(2**c,size=b,p=p)); cur=abs(M(ty,c,z,f))
            imp=True; it=0
            while imp and it<4:
                imp=False; it+=1
                for i in rng.permutation(b):
                    old=ty[i]
                    for T in rng.permutation(2**c):
                        ty[i]=int(T); v=abs(M(ty,c,z,f))
                        if v>cur*(1+1e-12): cur=v; old=int(T); imp=True
                    ty[i]=old
            sizes=tuple(sorted(np.unique(ty,return_counts=True)[1])) ; disj=all(T in [1<<y for y in range(c)] for T in ty)
            best.append((cur/hh,disj,tuple(int(x) for x in sizes)))
        print("c%d beta %.3f s%d best"%(c,be,s),max(best),"max over non-partition ends",max([x[0] for x in best if not x[1]],default=None),flush=True)
