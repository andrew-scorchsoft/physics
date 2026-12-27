from slnc import *
import sys,time
s=sm(1,1,0); F16=FAM+s; T10=F5+F5b; F16b=neg(F16)
c={}
for p in range(0,3):
  for q in range(0,4):
    if p+q: c["16+%d | %d"%(p,q)]=(F16+p*s,q*s)
for k in (1,2): c["16|%dx10"%k]=(F16,k*T10); c["16+%dx10|"%k]=(F16+k*T10,[])
c["16|10+1"]=(F16,T10+s); c["16+10|1"]=(F16+T10,s); c["16+1|10"]=(F16+s,T10)
c["16+16b|"]=(F16+F16b,[]); c["16+16b|16"]=(F16+F16b,F16); c["16|16"]=(F16,F16);c["16+16|16"]=(F16+F16,F16);c["|16+15"]=(FAM,F16b);
c["15|10"]=(FAM,T10);c["15|5"]=(FAM,F5);c["15|5b"]=(FAM,F5b);c["15+5|5"]=(FAM+F5,F5);c["15+5|5b"]=(FAM+F5,F5b)
c["10+5b+5+5|"]=(FAM+F5+F5,[]); c["10+10+5b|10"]=(FAM+F10,F10); c["10+10+5b|10b"]=(FAM+F10,neg(F10))
for k,(X,Y) in c.items():
    V=lor(1,0,X)+(lor(0,1,Y) if Y else [])
    for D in (2,int(sys.argv[1])):
        t=time.time(); N=run(V,D,verbose=False)
        print("V=(2,1)[X]+(1,2)[Y] X|Y =",k,"n",len(V),"D",D,"N0",N,round(time.time()-t,1),flush=True)
