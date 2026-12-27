from slnc import *
import sys,time
s=sm(1,1,0)
for name,V in (("(2,1)15 n=30",lor(1,0,FAM)),("(2,1)16 n=32",lor(1,0,FAM+s)),("(2,1)[15+2] n=34",lor(1,0,FAM+2*s)),("(2,1)15+(1,2)1",lor(1,0,FAM)+lor(0,1,s))):
    for D in (2,3,4):
        t=time.time(); print("SL(%d,C)"%len(V),name,"D",D,"N0",run(V,D),round(time.time()-t,1),flush=True)
