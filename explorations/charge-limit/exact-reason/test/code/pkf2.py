# from a saved fold: put it on a grid of resolution res once, then find the fold at each amplitude of a list on that same grid, reusing the factorisation
from fc import *
f,tag,res,AS=sys.argv[1],sys.argv[2],float(sys.argv[3]),eval(sys.argv[4]); nk=opts(sys.argv[5]) if len(sys.argv)>5 else {}
kapp=[None]   # slope dT/ds at the fold, remembered from the last fold; T below tol moves q by T^2/(2 slope) in q^2, about 1e-7
def tof(P,u,a,q2,T,L,h=.03,tol=3e-3):
    r=arck(P,u,a,q2,T,0.,'q2',L,itmax=12); assert r[3]; ub,qb,Tb=r[0],r[2],r[4]; best=r; x0,f0=0.,r[4][1]
    if abs(f0)<tol: return r
    ok=False
    h0=h if kapp[0] is None else min(max(-f0/kapp[0],-.25),.25)
    for hh in (h0,h,-h,h/4):
        r=arck(P,ub,a,qb,Tb,hh,'q2',L,itmax=12)
        if r[3]: ok=True; break
        L.fac=None
    assert ok; x1,f1=hh,r[4][1]
    for it in range(8):
        kapp[0]=(f1-f0)/(x1-x0) if f1!=f0 else kapp[0]
        if abs(f1)<tol: return r
        x=x1-f1*(x1-x0)/(f1-f0); x=min(max(x,x1-.25),x1+.25); r=arck(P,ub,a,qb,Tb,x,'q2',L,itmax=12)
        if not r[3]: x=(x+x1)/2; L.fac=None; r=arck(P,ub,a,qb,Tb,x,'q2',L,itmax=12)
        assert r[3]; x0,f0,x1,f1=x1,f1,x,r[4][1]
    return r
P,u,a,q2,T,q=loadf(f); L=LU(); t0=time.time()
# go to the first amplitude on the old grid
if abs(AS[0]-a)>1e-9:
    n=max(1,int(np.ceil(abs(AS[0]-a)/.006-1e-9)))
    for x in np.linspace(a,AS[0],n+1)[1:]: r=arck(P,u,x,q2,T,0.,'q2',L,itmax=15); assert r[3]; u,q2,T=r[0],r[2],r[4]
    a=AS[0]
N,_,_=newgrid(P,u,q2,res,**nk); v=rg(P,u,N); t=rg(P,T[0].reshape(u.shape),N).reshape(-1); N.setref(v); om=N.om()**2; nn=np.sqrt((om*t)@t/N.nrm()+T[1]**2); T=(t/nn,T[1]/nn); L=LU(); out=[]
u=v
for x in AS:
    r=arck(N,u,x,q2,T,0.,'q2',L,itmax=15); assert r[3],x
    r=tof(N,r[0],x,r[2],r[4],L); u,q2,T=r[0],r[2],r[4]; i=info(N,u,x,q2); q=np.sqrt(q2)/N.Dl; out.append((x,q))
    print('%s a=%.6f res=%.2f grid %dx%d s0=%g s1=%g  qc/qW=%.8f (T %.0e) K=%.5g phi=%.4f lapse=%.4f xi2=%.0e tail=%.0e node=%.1e  %.0fs nf=%d'%(tag,x,res,N.nw,N.ns,N.s0,N.s1,q,T[1],i['K'],i['phi'],i['lapse'],i['xi2'],i['tail'],i['node'],time.time()-t0,L.tot),flush=True)
    save('fold_%s_%.4f_r%g.npz'%(tag,x,res),N,u,x,q2,T0=T[0],T1=T[1],c7=N.c7,ref=N.ref)
o=np.array(sorted(out)); k=min(max(o[:,1].argmax(),1),len(o)-2) if len(o)>2 else 0
if k:
    c=np.polyfit(o[k-1:k+2,0]-o[k,0],o[k-1:k+2,1],2); x=-c[1]/2/c[0]; print('PARABOLA3 top q=%.8f at a=%.6f'%(np.polyval(c,x),o[k,0]+x))
    if len(o)>4:
        j=np.argsort(np.abs(o[:,0]-o[k,0]-x))[:5]; c=np.polyfit(o[j,0]-o[k,0],o[j,1],4 if len(j)>4 else 3); g=np.linspace(o[j,0].min(),o[j,0].max(),20001)-o[k,0]; y=np.polyval(c,g); print('QUARTIC5 top q=%.8f at a=%.6f'%(y.max(),g[y.argmax()]+o[k,0]))
print('TABLE',tag,res,' '.join('%.6f:%.8f'%(x[0],x[1]) for x in o))
