# toy: trace the nodeless curve in the (phi0, A0) plane by bisection along the normal (goes round folds in phi0)
from toy import *
import sys,time
De=float(sys.argv[1]); q=De*float(sys.argv[2]); m=max(np.sqrt(abs(De*(De-3))),1.5); T=float(sys.argv[3]); t0=time.time()
def C(X):
    try: return cls(shoot(abs(X[0]),X[1],De,q),De)
    except Exception: return 1
def onnormal(X,t,h):
    n=np.array([-t[1],t[0]]); us=np.linspace(-h,h,9); c=[C(X+u*n) for u in us]; k=[i for i in range(8) if (c[i]==-1)!=(c[i+1]==-1)]
    if not k: return None
    i=min(k,key=lambda i:abs(us[i]+us[i+1])); lo,hi=us[i],us[i+1]; cl=c[i]==-1
    for _ in range(46):
        mid=.5*(lo+hi)
        if (C(X+mid*n)==-1)==cl: lo=mid
        else: hi=mid
    u=lo if cl else hi  # take the side that crosses zero
    return X+u*n
gr=np.geomspace(.6,3,80)*m/q; c=[C((.05,x)) for x in gr]; k=[i for i in range(79) if c[i]!=-1 and c[i+1]==-1][-1]
X=onnormal(np.array([.05,(gr[k]+gr[k+1])/2]),np.array([1.,0]),gr[k+1]-gr[k]); t=np.array([1.,0.]); ds=.02; H=[]
while time.time()-t0<T and ds>1e-7:
    Y=onnormal(X+ds*t,t,.25*ds)
    if Y is None: ds/=2; continue
    d=data(Y[0],Y[1],De,q); s=shoot(Y[0],Y[1],De,q); fm=s.y[4].min(); rm=s.t[s.y[4].argmin()]
    if fm<1e-8 or (H and abs(d['mu']-H[-1][2])>.06): ds/=2; continue
    t=(Y-X)/np.linalg.norm(Y-X); X=Y; H.append((Y[0],Y[1],d['mu'],d['Q'],fm,rm,d['lapse0'],d['M'])); ds=min(ds*1.4,.04)
H=np.array(H); i=H[:,2].argmax(); print('De %g q/qW %g npts %d max mu %.5f (phi0 %.4f Q %.4f minf %.3g)'%(De,q/De,len(H),H[i,2],H[i,0],H[i,3],H[i,4]))
for h in H[::max(1,len(H)//14)].tolist()+[H[-1].tolist()]: print('  phi0 %.6f A0 %.6f mu %.5f Q %.5f minf %.3g at %.4f lapse0 %.3g | extRN(r) mu %.5f Q %.5f'%(*h[:7],np.sqrt(1+3*h[5]**2),h[5]*np.sqrt(1+3*h[5]**2)),flush=True)
