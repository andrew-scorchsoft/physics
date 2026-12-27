from star import *
import warnings; warnings.filterwarnings('ignore')
D,q=float(sys.argv[1]),float(sys.argv[2])
def find(f0,A=None):
    A=np.linspace(0.3,1.5,25) if A is None else A
    pv=None
    for a in A:
        s=run(D,q*D,f0,a,xmax=12)[0]
        if pv is not None and pv<=0 and s>0: return crit(D,q*D,f0,a-(A[1]-A[0]),a)
        pv=s
    return None
def measure(f0):
    c=find(f0)
    if c is None: return None
    s,g=info(D,q*D,f0,c[0]); s2,g2=info(D,q*D,f0,c[1])
    x=s.t; n=min(len(x),len(s2.t))
    # last x where both runs agree in R to 1e-7
    R2=np.interp(x,s2.t,s2.y[2]); ok=np.where(np.abs(R2-s.y[2])<1e-6*s.y[2]+1e-6)[0]
    ok=[i for i in range(len(x)) if x[i]<min(s2.t[-1],x[-1]) and abs(np.interp(x[i],s2.t,s2.y[2])-s.y[2][i])<3e-4*s.y[2][i]]
    # contiguous
    j=ok[-1]
    for k in range(1,len(ok)):
        if ok[k]!=ok[k-1]+1: j=ok[k-1];break
    r=s.y[2][j]; g=np.exp(x)*s.y[3]/s.y[2]
    n2=nu2(D,q*D,r)
    out=dict(f0=f0,A0=c[0],r=r,g=g[j],x=x[j],nu2=n2,nodes=int(np.sum(np.diff(np.sign(s.y[6][:j+1]))!=0)))
    m=j if True else 0
    # local mode split at a few points
    for lab,xx in (('a',x[j]-4),('b',x[j]-2),('c',x[j])):
        i=np.argmin(abs(x-xx)); ph=s.y[6][i]; L2=r/np.sqrt(1+6*r*r)
        y=s.y[1][i]*L2**2/2  # rho - rho_s from h'
        dl=y*s.y[7][i]
        if n2>0:
            v=np.sqrt(n2); out['Ap_'+lab]=(dl+(.5+v)*ph)*y**(.5-v)/(2*v); out['Bm_'+lab]=(dl+(.5-v)*ph)*y**(.5+v)/(-2*v)
        else: out['sl_'+lab]=dl/ph; out['logc_'+lab]=(dl+.5*ph)*y**.5
    return out
def show(o):
    print(' '.join('%s=%.6g'%(k,v) for k,v in o.items()) if o else None,flush=True)
if __name__=='__main__':
    for f in np.linspace(float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5])): print('%.5f'%f,end=' '); show(measure(f))
