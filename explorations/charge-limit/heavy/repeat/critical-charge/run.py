from ad import *
from t2 import seed
tag=sys.argv[1]; Dl=float(sys.argv[2]); qq=float(sys.argv[3]); opt=opts(sys.argv[4]); av=opt.pop('av',[5.,6.,6.5,7.,7.4]); kw=dict(nw=24,ns=66,s0=-4.,s1=7.,kap=5.,sc=.4,L=.9,sP=.4); kw.update(opt.pop('kw',{}))
P=P2(Dl=Dl,**kw); q2=(qq*Dl)**2; u,a,T=seed(P,qq*Dl,av); P.setref(u); L=LU(); L.its=(0,0); ds=opt.pop('ds0',.03)
rep(P,u,a,q2,tag+' onset'); 
for k in range(3):
    while True:
        r=arck(P,u,a,q2,T,ds,'a',L)
        if r[3] and np.abs(P.diag(r[0],q2)['phi'][2:-2]).max()>1e-3: break
        ds/=2; print('ds',ds)
        assert ds>1e-5
    u0,a0=u,a; u,a,_,_,T=r; rep(P,u,a,q2,tag+' s%d'%k); P.setref(u)
track(P,(a0,u0),(a,u),q2,None,tag,**opt)
