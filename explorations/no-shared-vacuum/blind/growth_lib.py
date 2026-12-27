"""Shared sprinkling routine."""
import numpy as np
from math import pi
def diamond(D,N,rng):
    """N uniform points in a causal diamond of volume N"""
    P=np.empty((0,D))
    while len(P)<N:
        q=rng.uniform(-1,1,(400000,D)); q=q[np.abs(q[:,0])+np.linalg.norm(q[:,1:],axis=1)<1]; P=np.vstack([P,q])
    vol={2:2.0,3:2*pi/3,4:2*pi/3}[D]     # 2 * (unit ball volume in D-1)/D
    return P[:N]*(N/vol)**(1/D)
