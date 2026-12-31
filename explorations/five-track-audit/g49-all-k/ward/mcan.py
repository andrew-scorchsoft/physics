import numpy as np,glob
from numpy import array as ar
# mc_chains.npy: one row per independent chain. Regenerate the raw samples with mcphase.py (about 15 minutes a seed).
names=['susy (1,1)','(1,-1)','(-1,i) literal']; B=np.load('mc_chains.npy'); n=len(B)
def est(m): return np.r_[m[:3]/m[0],40/3*m[3:6]/m[:3],112*m[6:9]/m[:3]]
f=est(B.mean(0)); J=ar([est((B.sum(0)-b)/(n-1)) for b in B]); e=np.sqrt((n-1)*((J.real-J.real.mean(0))**2).mean(0)); ei=np.sqrt((n-1)*((J.imag-J.imag.mean(0))**2).mean(0))
print('chains',n)
for t,o in (('Z_v/Z_0',0),('40/3<Q>',3),('112<Q^2>',6)):
    for j in range(3): print(f"{t:9s} {names[j]:15s} {f[o+j].real:+.4f} +- {e[o+j]:.4f}  im {f[o+j].imag:+.4f} +- {ei[o+j]:.4f}")
