"""Kaneko's kernels (zenodo.23091783, eq. (1) and section 6), copied from his LaTeX, with the continuum conditions checked exactly.
B phi = -F0 phi + int f(V) phi, f = e^-V sum a_k V^k/k!, density 1. F0 = 3 sum a_k H_k (fixed by g(0)=0)."""
import sys; from fractions import Fraction as Q
sys.path.insert(0,"../q0031/solve")
from family import rows,H
A={"BD":"1 -9 16 -8","K5":"1 -11.162625 34.121125 -54.2645 47.01 -16.704",
   "K7":"1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331"}
A={k:[Q(x) for x in v.split()] for k,v in A.items()}
F0={k:3*sum(b*H(Q(1),n) for n,b in enumerate(v)) for k,v in A.items()}
def ba(k): import numpy as np; return np.array([float(x) for x in A[k]]),-float(F0[k])
if __name__=="__main__":
    for k,v in A.items():
        M=[sum(x*y for x,y in zip(r,v)) for r in rows(len(v)-1)[0]]
        print(k,"M1,M3,M5 =",*[str(m) for m in M[:3]]," c-condition",M[3],"(must be nonzero)  F0 =",F0[k],float(F0[k])," sum a^2/F0^2 =",float(sum(x*x for x in v)/F0[k]**2))
