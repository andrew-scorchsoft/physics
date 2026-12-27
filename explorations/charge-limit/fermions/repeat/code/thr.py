from trace import *
import math
def mono(x,b,ds=.015):
    r=trace(x,b,ds0=ds,amax=1.6,nmax=500,dmin=1e-5);a=r[:,2];s=np.concatenate([[0],np.cumsum(np.hypot(np.diff(np.log(r[:,0])),np.diff(r[:,1])))])
    g=np.diff(a)/np.maximum(np.diff(s),1e-12);k=r[1:,3]>1e-4
    return g[k].min(),r
def bis(f,lo,hi,n=14):
    # f(lo)<0<f(hi), log
    for _ in range(n):
        m=math.sqrt(lo*hi)
        if f(m)<0:lo=m
        else:hi=m
    return math.sqrt(lo*hi)
if sys.argv[1]=='b2':
    for x in [1.076,1.08,1.09,1.1,1.15,1.2,1.3,1.4142,1.5,1.7,2,2.5,3,5,10,30]:
        f=lambda b:mono(x,b)[0]
        s=100/x**4*2; lo,hi=s/20,s*20
        if x<1.1: lo,hi=20,1e4
        b=bis(f,lo,hi);print('b2',x,round(b,4),'b x^4',round(b*x**4,3),'ends',f(lo)<0,f(hi)>0,flush=True)
if sys.argv[1]=='b1':
    for x in [.95,1.0,1.01,1.02,1.03,1.04,1.05,1.06,1.07,1.0756,1.08]:
        def f(b):
            r=trace(x,b);return r[-1,2]-.677495
        b=bis(f,20,2000,12);print('b1',x,round(b,3),flush=True)
if sys.argv[1]=='end':
    for x in [1.4142]:
        for b in [.01,.1,1,3,10,30,100,300]: line(x,b)
