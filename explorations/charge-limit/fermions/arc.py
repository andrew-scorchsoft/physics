# trace the curve dcb(y0, ln b0)=0 by walking round small circles (robust to folds)
from sh import *
import sys
def trace(h,B,start=None,n=400,st=0.02,amax=1e9,every=1,verb=True,stmin=1e-5,tmax=1e9):
    import time; T=time.time()
    f=lambda y,lb: shoot(y,np.exp(lb),B,h)['dcb']
    if start is None:
        l=1.02; start=((l-1)**.5*(l+3)**.5/l,-np.log(l))
    p=np.array(start); d=np.array([1.,-.35]); d/=np.hypot(*d); out=[]
    for i in range(n):
        ok=False
        while st>stmin and not ok:
            th0=np.arctan2(d[1],d[0]); ths=th0+np.linspace(-1.2,1.2,25)
            G=[f(p[0]+st*np.cos(t),p[1]+st*np.sin(t)) for t in ths]
            c=[]
            for j in range(24):
                if G[j]*G[j+1]<0:
                    try:t=brentq(lambda t:f(p[0]+st*np.cos(t),p[1]+st*np.sin(t)),ths[j],ths[j+1],xtol=1e-15,rtol=1e-15,maxiter=200)
                    except Exception: continue
                    r=shoot(p[0]+st*np.cos(t),np.exp(p[1]+st*np.sin(t)),B,h)
                    if abs(r['dcb'])<1e-4: c.append((abs(t-th0),t,r))
            if c:
                _,t,r=min(c,key=lambda u:u[0])
                if abs(t-th0)<0.35: ok=True; break
            st/=2
        if not ok: out.append(None); break
        d=np.array([np.cos(t),np.sin(t)]); p=p+st*d; out.append(r)
        if abs(t-th0)<0.1: st=min(st*1.5,0.05)
        if verb and i%every==0: print('b0 %.5f y0 %.6f a %.5f K0 %.4g Kmax %.4g xK %.2f xedge %.2f rho %.4g st %.1e'%(r['b0'],r['y0'],r['a'],r['K0'],r['Kmax'],r['xK'],r['xedge'],r['rho'],st),flush=True)
        if r['a']>amax or time.time()-T>tmax or r['b0']<1e-3: break
    return out
if __name__=="__main__":
    h,B=float(sys.argv[1]),float(sys.argv[2]); print('## h=%g B=%g'%(h,B)); o=trace(h,B,every=int(sys.argv[3]),tmax=float(sys.argv[4])); print('end',o[-1] is None)
