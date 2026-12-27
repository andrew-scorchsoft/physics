from saddle import *
import numpy as np
# limiting (central-singular) charge and max charge near merger
def run(e2,N,ds,nmax):
    s=Star(4,4.,N);L=[]
    def out(X,o,g):L.append((X[0],X[1],o['q'],o['gtt0'],o['m']))
    trace(s,np.sqrt(e2),p0=.05,ds=ds,nmax=nmax,out=out);L=np.array(L);q=L[:,2]
    ex=[i for i in range(1,len(q)-1) if (q[i]-q[i-1])*(q[i+1]-q[i])<0]
    print(e2,N,"max",q.max(),"last p0,f0,q",L[-1,0],L[-1,3],q[-1],"extrema",[(round(L[i,0],2),round(L[i,3],6),round(q[i],5)) for i in ex],flush=True)
for a in ((10.530025,110,.1,420),(10.5312,110,.1,420)):run(*a)
