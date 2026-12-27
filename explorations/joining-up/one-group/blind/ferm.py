"""Same lattice but only half-integer-spin (z-odd) multiplets allowed: N0 with full cubic anomaly cancelled."""
from slnc import *
import time,sys
s=sm(1,1,0); F=FAM+s; Fb=neg(F); od=lambda m: sum(i for t,i,_ in m)%2==1
c=[("SL32C 16",lor(1,0,F),True),("SL30C 15",lor(1,0,FAM),True),("SL34C 16|1",lor(1,0,F)+lor(0,1,s),True),("SL36C 16+1|1",lor(1,0,F+s)+lor(0,1,s),True),("SL64R 16",lor(1,0,F)+lor(0,1,Fb),False),("SL60R 15",lor(1,0,FAM)+lor(0,1,neg(FAM)),False),("SL142C",lor(1,0,F+Fb+Fb+11*s)+lor(0,1,12*s),True)]
for name,V,cx in c:
    for D in (3,5):
        if D==5 and len(V)>66: continue
        t=time.time(); print(name,"D",D,"odd only N0",run(V,D,verbose=False,filt=od,complexG=cx),"all reps",run(V,D,verbose=False,complexG=cx) if D==3 else '',round(time.time()-t,1),flush=True)
