"""Corollary 6 sanity checks: (1) T(G,h) definite when <h,G>=0; (2) mutually local black holes, all on the right side of h: T(G_a,G_b)>0 and Mcal>0 at random positions."""
import numpy as np
from core import *
from horizons import bps,E8
rng=np.random.default_rng(1); bad1=bad2=bad3=n1=n2=0
def Om(rng): z=rng.normal(size=3)+1j*np.exp(rng.normal(size=3)); return np.einsum('a,b,c',[z[0],1],[z[1],1],[z[2],1])
def orth(G,O): h=O.real*symp(G,O.imag)-O.imag*symp(G,O.real); return h*np.sign(np.trace(T(G,h)))
for t in range(5000):
    h=bps(rng); G=[orth(h,Om(rng))]; w=np.linalg.eigvalsh(T(G[0],h)); n1+=1; bad1+=w[0]*w[1]<=0
    # add BPS charges orthogonal to h and to all earlier ones, by rejection from the linear subspace
    for _ in range(2):
        A=np.array([[symp(g,e) for e in E8] for g in [h]+G]); ker=np.linalg.svd(A)[2][np.linalg.matrix_rank(A):]
        for k in range(200):
            g=(ker.T@rng.normal(size=len(ker))).reshape(2,2,2)
            if all(np.linalg.eigvalsh(T(g,g,f)).min()>0 for f in range(3)): G.append(g*np.sign(np.trace(T(g,h)))); break
    if len(G)<3: continue
    n2+=1; bad2+=any(np.linalg.eigvalsh(T(G[a],G[b])).min()<=0 for a in range(3) for b in range(a))
    bad3+=np.linalg.eigvalsh(Mcal(G,h,rng.normal(size=(3,3)))).min()<=0
print("single:",n1,"not definite",bad1,"| local triples:",n2,"T_ab not >0:",bad2,"Mcal not >0:",bad3)
