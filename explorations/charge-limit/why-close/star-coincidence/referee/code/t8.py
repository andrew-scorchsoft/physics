from saddle import *
for e2 in (4.6,4.9,5.0,5.05):
    s=Star(3,3.,70);L=[]
    trace(s,np.sqrt(e2),p0=.05,ds=.06,nmax=230,out=lambda X,o,g:L.append((X[0],o['q'],o['gtt0'])))
    L=np.array(L);q=L[:,1];ex=[(round(L[i,0],3),round(q[i],4)) for i in range(1,len(q)-1) if (q[i]-q[i-1])*(q[i+1]-q[i])<0]
    print(e2,"qmax",q.max(),"last",L[-1],"extrema",ex,flush=True)
