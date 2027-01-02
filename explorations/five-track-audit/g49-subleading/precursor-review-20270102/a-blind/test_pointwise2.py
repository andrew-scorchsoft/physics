"""Brute fixed-point sum (all coloured tuples) vs rectangle formula, e_n sources n<=5; also d_m^2 per-k U(1) check"""
import nek
from nek import *
mp.dps=50; nek.SGN=-1
d=mpf(10)**-12
import time
for N,ks in ((1,range(1,9)),(2,range(1,7)),(3,range(1,5)),(4,range(1,4))):
    a=[mpf('0.37'),mpf('-1.13'),mpf('0.81'),mpf('1.9')][:N]
    for k in ks:
        t=time.time();b=brute(a,k,d,5); r=reduced(a,k,5)
        err=max(abs(x-y)/(1+abs(x)) for x,y in zip(b,r))
        print(N,k,'tuples',sum(1 for _ in tuples(k,N)),'maxrelerr',mp.nstr(err,3),'n=0:',mp.nstr(b[0].real,12),round(time.time()-t,1),flush=True)
