# fold of the charge at fixed amplitude: q_c(a); then step it in a, and repeat it on other grids
from ad import *
P2.cut=.45; P2.knot=2.5
def tofold(P,u,a,q2,T,L,h=.03,tol=1e-3,itmax=10,verb=True):
    """(u,q2,T) a solution near a fold in q at fixed a. moves along the curve until the q-part of the unit tangent is zero. returns the fold"""
    s0,t0=0.,T[1]; pts=[(0.,T[1],q2)]; ub,qb,Tb=u,q2,T; s=None
    refac(P,u,a,q2*1.002,L)
    for h in (h,-h,h/4,-h/4,h/16):
        r=arck(P,u,a,q2,T,h,'q2',L,itmax=14)
        if r[3]: break
        print('    h fail',h,flush=True); L.fac=None
    if not r[3]: return dict(u=u,q2=q2,T=T,res=T[1],it=-1) if abs(T[1])<tol else None
    x0,x1=0.,h; f0,f1=T[1],r[4][1]; best=r
    for it in range(itmax):
        if abs(f1)<tol: return dict(u=best[0],q2=best[2],T=best[4],res=f1,it=it)
        x=x1-f1*(x1-x0)/(f1-f0); x=min(max(x,x1-.25),x1+.25); r=arck(P,ub,a,qb,Tb,x,'q2',L,itmax=12)
        if not r[3]: x=(x1+x)/2; r=arck(P,ub,a,qb,Tb,x,'q2',L,itmax=12)
        if not r[3]: print('    secant fail',x,f0,f1); return None
        x0,f0,x1,f1=x1,f1,x,r[4][1]; best=r
        if verb: print('    fold it',it,x1,f1,np.sqrt(best[2])/P.Dl,flush=True)
    return None
def info(P,u,a,q2):
    d=P.diag(u,q2); I=slice(2,-2); W=d['W']; sg=u[2:-2,:,6]; Kx=d['K'][I]; return dict(K=Kx.max(),phi=np.abs(d['phi'][I]).max(),xi2=np.abs(d['xi2'][I][:,2:]).max(),tail=tails(P,u),node=sg.min()/sg.max(),lapse=float(np.sqrt(np.abs((-d['gtt'][I][:,-1]*np.exp(2*P.s[I])).min()))))
def tang(P,u,a,q2,L):
    z=(np.zeros(u.size),1.); r=arck(P,u,a,q2,z,0.,'q2',L,itmax=12); return r
def fold_on(P,u,a,q2,T,res,tag='',**nk):
    """regrid a near-fold solution to resolution res and find the fold there"""
    N,_,_=newgrid(P,u,q2,res,**nk); v=rg(P,u,N); t=rg(P,T[0].reshape(u.shape),N); N.setref(v); om=N.om()**2; nn=np.sqrt((om*t.reshape(-1))@t.reshape(-1)/N.nrm()+T[1]**2); TT=(t.reshape(-1)/nn,T[1]/nn); L=LU(); r=arck(N,v,a,q2,TT,0.,'q2',L,itmax=15)
    if not r[3]: print('  regrid solve failed'); return None
    N.setref(r[0]); r=arck(N,r[0],a,r[2],r[4],0.,'q2',L,itmax=12); 
    if not r[3]: return None
    f=tofold(N,r[0],a,r[2],r[4],L)
    if f is None: print('  no fold found'); return None
    i=info(N,f['u'],a,f['q2']); q=np.sqrt(f['q2'])/N.Dl; print('%s a=%.6f res=%.2f grid %dx%d s0=%g s1=%g  qc/qW=%.7f (T %.0e) K=%.5g phi=%.4f lapse=%.4f xi2=%.0e tail=%.0e node=%.1e'%(tag,a,res,N.nw,N.ns,N.s0,N.s1,q,f['res'],i['K'],i['phi'],i['lapse'],i['xi2'],i['tail'],i['node']),flush=True)
    save('fold_%s_%.4f_r%g%s.npz'%(tag,a,res,'' if not nk else '_box'),N,f['u'],a,f['q2'],T0=f['T'][0],T1=f['T'][1],c7=N.c7,ref=N.ref); return N,f['u'],a,f['q2'],f['T'],q
def scan(P,u,a,q2,tag,dq=-.05,res=1.,h=.15,nmax=40,dlim=.6):
    """from a solution at (a,q2) go down in q along the curve until the tangent turns; return near-fold point"""
    N,cd,ct=newgrid(P,u,q2,res); v=rg(P,u,N); P=N; P.setref(v); L=LU(); r=tang(P,v,a,q2,L); 
    if not r[3]: r=arck(P,v,a,q2,(np.zeros(v.size),1.),0.,'q2',L,itmax=20,verb=True)
    assert r[3]; u,q2,T=r[0],r[2],r[4]; T=(-T[0],-T[1]) if T[1]>0 else T; P.setref(u); ds=h
    for k in range(nmax):
        r=arck(P,u,a,q2,T,ds,'q2',L); du=(np.abs(r[0]-u)*P.om().reshape(u.shape)/(1+.15*np.abs(u))).max()
        if not r[3] or du>2.5*dlim:
            ds/=2; assert ds>1e-4; continue
        u1,q21,T1=r[0],r[2],r[4]; i=info(P,u1,a,q21); print('  %s scan a=%.5f q=%.6f T=%+.4f K=%.5g phi=%.4f du=%.2f ds=%.3f'%(tag,a,np.sqrt(q21)/P.Dl,T1[1],i['K'],i['phi'],du,ds),flush=True)
        if T1[1]>0:
            f=T[1]/(T[1]-T1[1]); return (P,u1,a,q21,T1) if f>.5 else (P,u,a,q2,T)
        u,q2,T=u1,q21,T1; sm,cd1,ct1=core(P,u,q2)
        if cd1<.75*cd or ct1<.75*ct or tails(P,u)>1e-4:
            N,cd,ct=newgrid(P,u,q2,res); v=rg(P,u,N); t=rg(P,T[0].reshape(u.shape),N); N.setref(v); L=LU(); nn=np.sqrt((N.om()**2*t.reshape(-1))@t.reshape(-1)/N.nrm()+T[1]**2); TT=(t.reshape(-1)/nn,T[1]/nn); r=arck(N,v,a,q2,TT,0.,'q2',L,itmax=14); assert r[3]; P,u,q2,T=N,r[0],r[2],r[4]
        P.setref(u); ds*=min(1.6,max(.6,dlim/max(du,1e-3)))
def stepa(F,a2,tag,res,sub=1):
    """move the fold from amplitude a to a2"""
    P,u,a,q2,T,q=F; P.setref(u); L=LU(); refac(P,u,a,q2*1.002,L)
    for x in np.linspace(a,a2,sub+1)[1:]:
        r=arck(P,u,x,q2,T,0.,'q2',L,itmax=15)
        if not r[3]: print('  step in a failed at',x); return None
        u,q2,T=r[0],r[2],r[4]; P.setref(u)
    return fold_on(P,u,a2,q2,T,res,tag)
def loadf(f): P,u,a,q2=start(f); z=np.load(f); T=(z['T0'],float(z['T1'])); P.ref=np.ascontiguousarray(z['ref']); return P,u,a,q2,T,np.sqrt(q2)/P.Dl
