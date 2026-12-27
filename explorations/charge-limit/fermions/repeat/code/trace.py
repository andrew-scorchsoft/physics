from lib import *
import sys
def wmap(V,b,x):
    d=min(1.,2*max(b,1e-9)**-.4); s=.03; z=V/s
    return 1+V-(1-d)*s*(np.logaddexp(0,z)-0*np.log(2))
def F(p,x,b,tol):
    o=shoot(np.exp(p[0]),wmap(p[1],b,x)/x,x,b,tol,10.)
    return (o[0] if o[2]==1 else np.nan),o[1],o
def trace(x,b,ds0=.03,tol=1e-10,dmin=1e-13,nmax=3000,amax=30.):
    p=np.array([0.,-1.]);t=np.array([0.,1.]);ds=ds0;rows=[(1.,0.,0.,0.)]
    while len(rows)<nmax and ds>dmin:
        n=np.array([-t[1],t[0]]);q=p+ds*t
        c0,c1=0.,ds*1e-2;ok=False
        g0,a0,_=F(q,x,b,tol);g1,a1,_=F(q+c1*n,x,b,tol)
        for it in range(10):
            if not(np.isfinite(g0) and np.isfinite(g1)) or g1==g0:break
            c2=c1-g1*(c1-c0)/(g1-g0)
            if abs(c2)>.5*ds:break
            c0,g0=c1,g1;c1=c2;g1,a1,o=F(q+c1*n,x,b,tol)
            if abs(g1)<1e-8 or abs(c1-c0)<1e-16: ok=np.isfinite(g1);break
        if not ok: ds*=.5;continue
        pn=q+c1*n;t=(pn-p)/np.linalg.norm(pn-p);p=pn;rows.append((np.exp(p[0]),wmap(p[1],b,x),a1,ds))
        ds=min(ds*1.5,ds0)
        if a1>amax:break
    return np.array(rows)
def folds(r,eps=1e-4):
    a=r[:,2];out=[];hi=lo=a[0];ih=il=0;d=1
    for i,v in enumerate(a):   # hysteresis extrema
        if d==1:
            if v>hi:hi=v;ih=i
            elif v<hi-eps: out.append(ih);d=-1;lo=v;il=i
        else:
            if v<lo:lo=v;il=i
            elif v>lo+eps: out.append(il);d=1;hi=v;ih=i
    return [(round(float(a[i]),5),round(float(r[i,0]),4),round(float(r[i,1]),4)) for i in out]
def throat(r,x,b):
    o,T=shoot(r[-1,0],r[-1,1]/x,x,b,1e-10,10.,True)
    A=T[:,7]/np.exp(T[:,1]);m=(abs(A-2**-.5)<.01)&(abs(T[:,5])<.02)
    if not m.any(): return (0,0,0)
    i=np.where(m)[0];mid=i[len(i)//2];return (round(float(T[i[-1],0]-T[i[0],0]),2),round(float(T[mid,4]),4),round(float(np.exp(2*T[mid,2])),4))
def line(x,b,**k):
    r=trace(x,b,**k);s=f'x={x} b={b} amax={r[:,2].max():.5f} folds{folds(r)} end a={r[-1,2]:.5f} R0={r[-1,0]:.4f} w0={r[-1,1]:.4f} n={len(r)} ds={r[-1,3]:.0e} throat(len,alpha,R)={throat(r,x,b)}'
    print(s,flush=True);return r
if __name__=='__main__':
    bs=[float(v) for v in sys.argv[2].split(',')]
    for x in [float(v) for v in sys.argv[1].split(',')]:
        for b in bs: line(x,b)
