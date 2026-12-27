from zero import *
import warnings; warnings.filterwarnings('ignore')
def meas(D,q,f0,A):
    pv=None;c=None
    for a in A:
        s=run(D,q*D,f0,a,xmax=12)[0]
        if pv is not None and pv<=0 and s>0: c=crit(D,q*D,f0,a-(A[1]-A[0]),a);break
        pv=s
    if c is None: return None
    s,_=info(D,q*D,f0,c[0]); x=s.t; g=np.exp(x)*s.y[3]/s.y[2]
    w=x>0; i=np.where(w)[0][np.argmin(g[w])] if s.y[3][-1]>0 else None
    if i is None or i==len(x)-1:
        # closing side: take where g*exp(x)... use last point with g smooth: min of |g| growth -> use other side
        s,_=info(D,q*D,f0,c[1]); x=s.t; g=np.exp(x)*s.y[3]/s.y[2]; w=np.where((x>0))[0]; i=w[np.argmin(g[w])]
    r=s.y[2][i]+s.y[3][i]*np.exp(x[i])*.5; r=s.y[2][i]
    n2=nu2(D,q*D,r); L2=r/np.sqrt(1+6*r*r); y=s.y[1][i]*L2**2/2; ph=s.y[6][i]; dl=y*s.y[7][i]
    v=np.sqrt(abs(n2)); 
    A_=(dl+(.5+v)*ph)*y**(.5-v) if n2>0 else np.nan
    B_=-(dl+(.5-v)*ph)*y**(.5+v) if n2>0 else np.nan
    sl=dl/ph
    return dict(f0=f0,A0=c[0],r=r,gmin=g[i],x=x[i],nu2=n2,nodes=int(np.sum(np.diff(np.sign(s.y[6][:i+1]))!=0)),A=A_,B=B_,slope=sl)
if __name__=='__main__':
    D,q=float(sys.argv[1]),float(sys.argv[2])
    lo,hi,n=float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]); a=float(sys.argv[6]); b=float(sys.argv[7])
    for f in np.linspace(lo,hi,n): show(meas(D,q,f,np.linspace(a,b,int(sys.argv[8]) if len(sys.argv)>8 else 25)))
