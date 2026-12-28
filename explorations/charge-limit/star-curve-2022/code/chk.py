import numpy as np
from tab import load
from scipy.interpolate import CubicSpline
for e,fn,Qs in (('.45','../work/t45.ld',(45,60,80)),('.5','t50.ld',(8.3,23.26,46))):
    R=load(fn);R=[r for r in R if r['QN']<400]; Q=np.log([r['QN'] for r in R])
    for q in Qs: print(e,q,[(k,float('%.8g'%CubicSpline(Q,[r[k] for r in R])(np.log(q)))) for k in('s0','Om','M','Nmin','rmin','sig0')])
