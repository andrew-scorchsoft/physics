from toy import *
import sys
De=float(sys.argv[1]); q=De*float(sys.argv[2]); ps=[float(x) for x in sys.argv[3].split(',')]
def C(p0,g):
    try: return cls(shoot(p0,g,De,q),De)
    except Exception: return 1
m=max(np.sqrt(abs(De*(De-3))),1.5)
g0=None
for p0 in ps:
    if g0 is None: gr=np.geomspace(.6,12,70)*m/q
    else: gr=g0*np.geomspace(.8,1.6,25)
    c=[C(p0,g) for g in gr]
    k=[i for i in range(len(c)-1) if c[i]!=-1 and c[i+1]==-1]
    if not k: print(p0,'none',c); g0=None; continue
    lo,hi=gr[k[-1]],gr[k[-1]+1]; g0=hi
    for _ in range(55):
        mid=.5*(lo+hi)
        if C(p0,mid)==-1: hi=mid
        else: lo=mid
    # use hi side (crosses zero): truncate at small P
    s=shoot(p0,hi,De,q); d=data(p0,hi,De,q); rh=d['Q']; 
    y=s.y;r=s.t; f=y[4]; N2=f*np.exp(y[5]-y[5,-1]); 
    print('%.4f mu %.6f Q %.6f M %.6f A0/lapse %.4f lapse0 %.3e min f %.3e at r=%.4f  zero at %.2f'%(p0,d['mu'],d['Q'],d['M'],hi,d['lapse0'],f.min(),r[f.argmin()],r[-1]),flush=True)
