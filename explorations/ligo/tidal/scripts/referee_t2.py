from referee_search import *
import time
# validation: Read et al SLy full
ps,h,p,e=crust(nt=1.0)
G2,G3=2.988,2.851; r1,r2=10**14.7,1e15
K1,G1,a1=ps[4][3],ps[4][4],ps[4][5]
q=[list(x) for x in ps]
for r,G in ((r1,G2),(r2,G3)):
    R=r*GCC; pp=K1*R**G1; ee=(1+a1)*R+pp/(G1-1); K1=pp/R**G; a1=ee/R-1-pp/R/(G-1); G1=G
    q.append([0,np.log((ee+pp)/R),0,K1,G,a1,1.0])
arr=(P*len(q))(*[P(int(x[0]),*x[1:]) for x in q])
for ns in (8,16,40,120):
    hh=np.linspace(.1,1.,300); o=seq(arr,hh,ns); i=np.argmax(o[:,0]); 
    print("SLy",ns,"Mmax",o[i,0],"R14",np.interp(1.4,o[:i,0],o[:i,1]),"L14",np.interp(1.4,o[:i,0],o[:i,2]),"modes change at",o[np.argmax(o[:,4]>0),0])
from scipy.optimize import brentq
print("Single jump then stiff, jump set so Mmax=2")
for s in (1/3,.5,1):
  for nt in (0,.75,1.,1.5):
    base=crust(nt=nt) if nt else None
    g=lambda de: summary(build(base,[(de,s,1)]),ns=30,n=300)[0]-2.0
    try: de=brentq(g,(0. if nt else 50.),5000,xtol=.01) if (not nt or g(0)>0) else np.nan
    except Exception as ex: de=np.nan
    print("s %.3f nt %.2f"%(s,nt),"de",de,summary(build(base,[(de if de==de else 0,s,1)]),ns=30,n=300), "Mmax with de=0",g(0)+2 if nt else "")
t=time.time(); 
for i in range(50): summary(build(base,[(100,s,10),(100,s,10),(200,s,2)]))
print((time.time()-t)/50)
