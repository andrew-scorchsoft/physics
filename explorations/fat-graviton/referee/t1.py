from fg import *
import time
# kernel checks
import direct
t=time.time()
for L in (.06,.1):
    tb=T(fat_tab(L)); print("tab",time.time()-t)
    def pot(L_):
        r=np.geomspace(.01,80,40001);x=np.log(r);g=CubicSpline(x,-np.exp(-(.914*r/L)**3)/r).antiderivative();sp=CubicSpline(x,g(x[-1])-g(x));return lambda q:sp(np.log(q))
    direct.potential=pot
    for h in (0,1,2):
        for s in (.056,.1):
            N,m=M.HARM[h];p=M.PAT[N];k=kern(L,s,p["tp"],p["ta"])
            print(L,h,s,"mine",-k@(M.geometry(m,N,.0)*K*W),"real-space",direct.torque(h,s,L))
# off centre: empirical vs exact J0
for lam in (None,.005,.01,.03,.1):
    for d in (.05,.1,.15):
        s=np.array([.056,.1,.3])
        e=F.off(np.full(3,d),s,lam)
        tb=NEW if lam is None else T(yuk_tab([lam],[1]))
        x=tb.at(s,.0002,np.full(3,d))/tb.at(s,.0002,np.zeros(3))
        print("range",lam,"d",d,"120: empirical",e[:,0].round(4),"exact",x[:,0].round(4),"| 18:",e[:,1].round(4),x[:,1].round(4))
