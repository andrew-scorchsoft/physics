from saddle import *
import pickle
def find(d,De,N,e2s,ds=.05,nmax=110):
    s=Star(d,De,N);pts=trace(s,np.sqrt(e2s),p0=.03,ds=ds,nmax=nmax)
    G=[np.linalg.norm(p[2][-1])*1 for p in pts]
    # first local min
    i=next((i for i in range(8,len(G)-1) if G[i]<G[i-1] and G[i]<=G[i+1]),len(G)-1)
    u,X,det,g=saddle(s,pts[i][1],pts[i][0]);return s,u,X,det
for d,De,f in [(4,3.,1.03),(4,4.,1.006),(4,6.,1.),(4,2+5**.5,1.006),(3,2.,1.16),(3,3.,1.07),(3,4.,1.05),(4,3.1837,1.01)]:
  for N in (50,70):
    try:
        b=Star(d,De,10).bal()**2
        s,u,X,det=find(d,De,N,b*f)
        o=s.obs(u);print(d,De,N,"e2=%.10f ratio(e)=%.7f"%(u[-1]**2,u[-1]/np.sqrt(b)),X,"det %.3g q=%.5f m=%.5f f0=%.5f"%(det,o['q'],o['m'],o['gtt0']),"e2*9/40=%.5f"%(u[-1]**2*9/40),flush=True)
        pickle.dump((d,De,N,u,X),open("sad_%g_%.4f.pkl"%(d,De),"wb"))
    except Exception as ex:print(d,De,N,"fail",repr(ex),flush=True)
