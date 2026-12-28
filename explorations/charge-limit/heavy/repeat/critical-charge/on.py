# onset amplitude (scalar-free background + linear zero mode) on several grids
from ad import *
from t2 import seed
Dl,q,n=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); av=eval(sys.argv[4])
for kw in eval(sys.argv[5]):
    k=dict(nw=24,ns=80,s0=-5.,s1=8.,kap=5.,sc=.4,L=1.,sP=.4); k.update(kw); t=time.time(); P=P2(n=n,Dl=Dl,**k); u,a,T=seed(P,q*Dl,av); d=P.diag(u,(q*Dl)**2); print(kw,'ONSET %.6f'%a,'c7 %.3g'%P.c7,'K %.4f xi2 %.1e'%(d['K'][2:-2].max(),d['xi2'][2:-2].max()),'tails %.1e'%tails(P,u),'%.0fs'%(time.time()-t),flush=True)
