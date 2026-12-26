"""Referee's check of claim 5. Two routes, neither using the authors' code.
A: 1-D posterior/prior in the binary value. B: flat priors on Lambda1, Lambda2 mean likelihood ~ sample density in
(Lambda1, Lambda2, q); integrate that along each star family's curve over a flat-component-mass prior on q."""
import sys
from referee_star import *
d=sys.argv[1]; rng=np.random.default_rng(3)
LT=lambda q,a,b:16/13*((1+12*q)*a+(q+12)*q**4*b)/(1+q)**5
Mc=1.1865
def curve(s,L14):
    "Lambda(m) for p=s(e-e0), scaled so Lambda(1.4)=L14"
    a=build(None,[(300,s,1)]); hc=np.linspace(.02,1.,400); o=seq(a,hc,16); i=np.argmax(o[:,0]); M,L=o[:i,0],np.log(o[:i,2])
    x=np.interp(-np.log(L14),-L,M); return lambda m:np.exp(np.interp(m*x/1.4,M,L))
for name in ("low","high"):
    a=np.genfromtxt(f"{d}/{name}.dat.gz",names=True); m1,m2,l1,l2=[a[k] for k in ("m1_detector_frame_Msun","m2_detector_frame_Msun","lambda1","lambda2")]
    q=m2/m1; L=LT(q,l1,l2); n=len(q); g=np.arange(0,1500,10.)
    # A prior of Lt with q drawn from posterior and flat Lambda up to 5000, plus alternative with q from flat-mass prior
    for tag,qq in (("q post",np.repeat(q,400)),("q prior",None)):
        if qq is None: 
            u=rng.uniform(q.min(),1,4000000); w=u**-1.2*(1+u)**.4; qq=u[rng.random(len(u))<w/w.max()]
        P=LT(qq,rng.uniform(0,5000,len(qq)),rng.uniform(0,5000,len(qq)))
        for h in (25.,50.):
            K=lambda X,nn: np.array([(np.exp(-.5*((X-x)/h)**2)+np.exp(-.5*((X+x)/h)**2)).sum()/nn for x in g[::2]])
            Ps=P[P<1800]; Ps=Ps[:300000]; r=K(L,n)/K(Ps,1); x=g[::2]; print(name,tag,h,"peak",x[r.argmax()],"best ratio above 440/500/540/600:",[round(r[x>=t].max()/r.max(),3) for t in (440,500,540,600)],"argmax>540",x[x>=540][r[x>=540].argmax()])
    # B
    Q=np.linspace(max(.5,q.min()),1,21); pr=Q**-1.2*(1+Q)**.4
    def ev(f,h=80.,hq=.04,idx=slice(None)):
        t=0.
        for Qi,p in zip(Q,pr):
            M1=Mc*Qi**-.6*(1+Qi)**.2; A,Bb=f(M1),f(M1*Qi)
            k=lambda X,x:np.exp(-.5*((X-x)/h)**2)+np.exp(-.5*((X+x)/h)**2)
            kq=np.exp(-.5*((q[idx]-Qi)/hq)**2)+np.exp(-.5*((2-q[idx]-Qi)/hq)**2)
            t+=p*(k(l1[idx],A)*k(l2[idx],Bb)*kq).sum()
        return t
    G=np.array([20,60,100,140,180,220,260,300,350,400,469,500,550,600,650,700,800])
    for s in (1/3,1.):
      for h in (50.,100.):
        e=np.array([ev(curve(s,x),h) for x in G]); print(name,"curve route s=%.2f h=%d"%(s,h),"best L14",G[e.argmax()],"best L14>=469:",round(e[G>=469].max()/e.max(),3),"at",G[G>=469][e[G>=469].argmax()],"at 20:",round(e[0]/e.max(),3),flush=True)
