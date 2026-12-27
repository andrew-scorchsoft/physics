"""Relative anomaly classes (orbifold agent's cocycle) of the level-matched 222a lifts, then an absolute value by interfaces to frame 111."""
import sys; sys.path.insert(0,'../orbifold'); sys.dont_write_bytecode=True
from test_frames import *
from interface import matches
import random
def good(s): return [(t,i,j) for t,(k,i,j) in enumerate(s.lifts()) if all(s.levelmatch(x) for x in s.secs(i,j).values())]
def table(s,L,ref):
    G0=Group(ref); Z=cycles(G0.tab); T=[]
    for t,i,j in L:
        al=alpha(s.L,G0,Group([i,j])); T.append([sum(c*al(*x) for x,c in z.items())%1 for z in Z])
    return T
s1=Setup(*FR['5d-111']); s2=Setup(*FR['5d-222a']); L1=good(s1); L2=good(s2)
T1=table(s1,L1,L1[0][1:]); T2=table(s2,L2,L2[0][1:])
g=next(a for a in range(len(T1[0])) if any(v[a] for v in T1))
A1=[v[g] for v in T1]; A2=[max(v,key=lambda x:x.denominator) for v in T2]
print('111 classes',[(t[0],str(a)) for t,a in zip(L1,A1)]); print('222a relative',[(t[0],str(a)) for t,a in zip(L2,A2)],flush=True)
# rational equivariant isometry: axes r1,r2,r3 -> r1+r2, r1-r2, u-w (norms 1 -> 2) needs an odd-dimensional rescaling: search over I
Q=sp.Matrix(s1.Q.tolist())
print('axis norms',[[(sp.Matrix(a).T*Q*sp.Matrix(a))[0] for a in s.ax] for s in (s1,s2)])
