from slnc import *
import sys,time
s=sm(1,1,0); F16=FAM+s
for (p,q) in ((0,1),(0,3),(1,2),(1,0)):
    V=lor(1,0,F16+p*s)+(lor(0,1,q*s) if q else [])
    for D in (4,5,6):
        t=time.time(); N=run(V,D,verbose=False)
        print("X|Y = 16+%d|%d"%(p,q),"n",len(V),"D",D,"N0",N,round(time.time()-t,1),flush=True)
