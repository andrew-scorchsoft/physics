from slnc import *
import sys,time
s=sm(1,1,0)
f=lambda m: sum(i for t,i,_ in m)%2==1
c={}
for k in (1,2,3): c["(2,1)[5+%d]"%k]=lor(1,0,F5+s*k)
for k in (1,2): c["(2,1)5+(1,2)%d"%k]=lor(1,0,F5)+lor(0,1,s*k)
c["(2,1)[5+1]+(1,2)1"]=lor(1,0,F5+s)+lor(0,1,s)
c["(2,1)[5+5b]"]=lor(1,0,F5+F5b)
c["(2,1)5+(1,2)5"]=lor(1,0,F5)+lor(0,1,F5)
c["(2,1)10"]=lor(1,0,F10)
c["(2,1)[10+1]"]=lor(1,0,F10+s)
c["(2,1)[10+5]"]=lor(1,0,F10+F5)
c["(2,1)[10+5b]"]=lor(1,0,F10+F5b)
for k,V in c.items():
    for D in range(3,int(sys.argv[1])+1):
        t=time.time(); N=run(V,D,anom=False,filt=f,verbose=False)
        print(k,"n",len(V),"D",D,"N0 (no anomaly, fermionic reps only)",N,round(time.time()-t,1),flush=True)
        if N: break
