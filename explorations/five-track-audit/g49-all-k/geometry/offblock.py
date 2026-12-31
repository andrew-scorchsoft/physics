"""Lemma 6: off-block part (scale >= s) of v=l L^{-1}N is O(1/s) although |v|=O(1)."""
import numpy as np
from geom import *
s=Sp(3);rng=np.random.default_rng(0)
for S,r in ((10,1),(100,1),(1000,1),(1000,30)):
    y=point(s,[r*np.array([.5,0]),-r*np.array([.5,0]),S*np.array([.6,.8j])]);L,G,H,lm,D=s.geometry(y);Li=np.linalg.inv(L);m=0
    for _ in range(200):
        N=rng.normal(size=9);N/=np.linalg.norm(N);v=lm@(Li@N)
        B1,B2,I,J=s.unpack(v)
        # basis: point() keeps particle 3 (far) as index 2 up to O(1/S)
        m=max(m,np.sqrt(sum(abs(B[2,:2])**2 for B in (B1,B2)).sum()+sum(abs(B[:2,2])**2 for B in (B1,B2)).sum()))
    print(S,r,'max off-block |v| * s =',m*S)
