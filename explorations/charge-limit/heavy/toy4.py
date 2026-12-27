# toy: follow the nodeless branch by phi0 with adaptive step, tracking the A0 root continuously
from toy import *
import sys
De=float(sys.argv[1]); q=De*float(sys.argv[2]); m=max(np.sqrt(abs(De*(De-3))),1.5); T=float(sys.argv[3])
import time; t0=time.time()
def C(p0,g):
    try: return cls(shoot(p0,g,De,q),De)
    except Exception: return 1
def root(p0,g,w=.02):
    gr=g*np.linspace(1-w,1+w,17); c=[C(p0,x) for x in gr]; k=[i for i in range(16) if c[i]!=-1 and c[i+1]==-1]
    if not k: return None
    i=min(k,key=lambda i:abs(gr[i]-g)); lo,hi=gr[i],gr[i+1]
    for _ in range(50):
        mid=.5*(lo+hi)
        if C(p0,mid)==-1: hi=mid
        else: lo=mid
    return hi
hist=[]; p=.05; dp=.03
g=root(.05,1.03 if False else (m/q)*1.0,.6) if False else None
gr=np.geomspace(.6,3,80)*m/q; c=[C(p,x) for x in gr]; k=[i for i in range(79) if c[i]!=-1 and c[i+1]==-1][-1]; g=root(p,gr[k+1],.03)
out=None
while time.time()-t0<T and dp>2e-7 and p<1.3:
    gg=g if len(hist)<2 else g+(hist[-1][1]-hist[-2][1])*(dp)/(hist[-1][0]-hist[-2][0]); 
    g2=root(p+dp,gg,.004)
    d=None
    if g2: d=data(p+dp,g2,De,q); s=shoot(p+dp,g2,De,q); fm=s.y[4].min(); rm=s.t[s.y[4].argmin()]
    if d is None or fm<1e-8 or (hist and abs(d['mu']-hist[-1][2])>.05): dp/=2; continue
    p+=dp; g=g2; hist.append((p,g,d['mu'],d['Q'],fm,rm,d['lapse0'])); dp=min(dp*1.3,.03)
mu=np.array([h[2] for h in hist]); i=mu.argmax()
print('De %g q/qW %g: npts %d max mu %.5f (phi0 %.4f, Q %.4f, minf %.3g)'%(De,q/De,len(hist),mu[i],hist[i][0],hist[i][3],hist[i][4]),' last: phi0 %.6f mu %.5f Q %.5f minf %.3g at r %.4f lapse0 %.3g'%(hist[-1][0],hist[-1][2],*hist[-1][3:]),'extremal RN mu(r)=%.5f Q=%.5f'%(np.sqrt(1+3*hist[-1][5]**2),hist[-1][5]*np.sqrt(1+3*hist[-1][5]**2)),flush=True)
