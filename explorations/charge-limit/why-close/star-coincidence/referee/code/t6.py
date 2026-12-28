from saddle import *
def run(e2,N=50,ds=.05,nmax=260,every=20):
    s=Star(4,4.,N);L=[]
    def out(X,o,g):L.append((X[0],X[1],o['q'],o['gtt0'],o['m']))
    trace(s,np.sqrt(e2),p0=.05,ds=ds,nmax=nmax,out=out);L=np.array(L)
    q=L[:,2];ex=[i for i in range(1,len(q)-1) if (q[i]-q[i-1])*(q[i+1]-q[i])<0]
    print("e2=%.6f n=%d qmax=%.5f last p0=%.3f f0=%.2e q=%.5f extrema:"%(e2,len(q),q.max(),L[-1,0],L[-1,3],q[-1]),[(round(L[i,0],3),round(q[i],5)) for i in ex][:6],flush=True)
for e2 in (3.245**2,10.5,10.5310,10.5313,10.5314,10.54,10.56,10.60):run(e2)
