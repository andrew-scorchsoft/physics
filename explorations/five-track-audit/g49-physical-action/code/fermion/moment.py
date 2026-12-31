"""Relative sign kappa of  P = [wbar^{ad} w_{bd} + kappa * abar^{ad,al} a_{al,bd}]_traceless
(natural matrix order) from <J V V> with J=e^{i(H_m-H_n)} the SU(2)_R raising current (dimension-1, picture 0),
the operator onto which the localised quartic NS potential projects.  Same vertex algebra and the same
phases u(op) that were solved from the six cubic fermion disks."""
import numpy as np
from cubic import *
def kappa(col=1,**kw):
    r=run(**dict(kw)); alg=r['alg']; ybar=kw.get('ybar',1); sd=kw.get('sd',1); out=set()
    u=lambda s,o: np.exp(2j*np.pi*s[o])
    for s in r['sols'][:60]:
        for (ad,bd) in((1,2),(2,1)):
            # wbar^{ad} w_bd  ->  wbar_{o} * cf
            o,cf=raise_dot(ad,sd)
            VW=(Vw(o,ybar),Vw(bd,-ybar)); J=add(*VW); J=neg(J); J=J[:5]+(F(0),F(0))
            tw=alg.corr(J,*VW)*u(s,VW[0])*u(s,VW[1])/cf      # coefficient of wbar^{ad}w_{bd}
            # target tensor for a a : sum_al sgb^mu_{ad al} sg^nu_{al bd} a_mu a_nu, expand in X^{+-} legs
            vals=[]
            for i,pr in ((0,(1,2)),(1,(0,3))):
              for t in(1,-1):
                for j,pq in ((0,(1,2)),(1,(0,3))):
                  for t2 in(1,-1):
                    V1,V2=Vpsi(i,t),Vpsi(j,t2)
                    lat=alg.corr(J,V1,V2)
                    # field along op +e: X^{s'} with s'=+1 for i=0, -1 for i=1 (see cubic.leg)
                    s1=t*(1 if i==0 else -1); s2=t2*(1 if j==0 else -1)
                    # a_mu = (X^+ + X^-)/sqrt2 , a_nu = (X^+ - X^-)/(sqrt2 i)
                    c1=(1/np.sqrt(2),s1/(1j*np.sqrt(2))); c2=(1/np.sqrt(2),s2/(1j*np.sqrt(2)))
                    tar=sum(c1[p]*c2[q]*(sgb[pr[p]]@sg[pq[q]])[ad-1,bd-1] for p in(0,1) for q in(0,1))
                    if abs(lat)<1e-9: 
                        assert abs(tar)<1e-9; continue
                    vals.append(lat*u(s,V1)*u(s,V2)*2/tar)     # na^2=2
            for v in vals: out.add(complex(np.round(v/tw,6)))
    return r['I1'],r['I2'],out
if __name__=="__main__":
    for kw in [dict(),dict(ybar=-1),dict(seed=3),dict(sd=-1),dict(su=-1),dict(gphase=.25),dict(naive=True)]:
        print(kw,"I1,I2,kappa =",kappa(**kw))
