from seed import *
def newton2(g,U,free,cons,itmax=12,tol=1e-8,verb=0,cap=.5):
    """free: list of parameters: list of (w,{p:al},val): <w,U>+sum al*p=val"""
    U=U.copy(); sts=[]; m=len(free)
    for it in range(itmax):
        R,d,c=g.F(U,True); rhs=[-R.ravel()]+[-g.dF(U,k).ravel() for k in free]; X=g.btsolve(c,np.stack(rhs,1)); X=[X[:,k].reshape(g.shape) for k in range(m+1)]
        g.X=X
        A=np.array([[ (w*X[1+j]).sum()+al.get(free[j],0.) for j in range(m)] for w,al,val in cons]); r=np.array([val-(w*U).sum()-sum(al[k]*g.p[k] for k in al)-(w*X[0]).sum() for w,al,val in cons])
        dp=np.linalg.solve(A,r); dU=X[0]+sum(dp[j]*X[1+j] for j in range(m)); st=max(np.abs(dU).max(),np.abs(dp).max()); f=min(1,cap/st); U+=f*dU; g.set(**{k:g.p[k]+f*dp[j] for j,k in enumerate(free)}); sts.append(st)
        if verb: print('   it',it,'step %.2e res %.2e'%(st,np.abs(R).max()),[g.p[k] for k in free],flush=True)
        if not np.isfinite(st) or st>1e4: return None
        if st<tol or (it>2 and st<3e-6 and st>.2*sts[-2]): g.X=X; return U
    return None
class Track:
    def __init__(t,g,U,par='T',name='x'): t.g,t.U,t.par,t.name=g,U,par,name; t.nn=g.ny*g.nt; t.tan=None; t.k=0; t.log=open(name+'.log','a'); t.wP=1.; t.gauge()
    def gauge(t): t.w=dip(t.g); t.val=(t.w*t.U).sum()
    def solve(t,U,cons,**k):
        g=t.g; p0=dict(g.p)
        try: r=newton2(g,U,['z0',t.par],[(t.w,{},t.val)]+cons,**k)
        except Exception as e: r=None
        if r is None or r[...,[0,1,2,4]].min()<=0: g.set(**p0); return None
        return r
    def tangent(t):
        g=t.g; newton2(g,t.U,['z0',t.par],[(t.w,{},t.val),(0*t.w,{t.par:1.},g.p[t.par])],itmax=1); X=g.X; 
        zp=-(t.w*X[2]).sum()/(t.w*X[1]).sum(); T=X[2]+zp*X[1]; nr=np.sqrt((T**2).sum()/t.nn+t.wP); tn=(T/nr,1/nr,zp/nr)
        if t.tan is not None and (tn[0]*t.tan[0]).sum()/t.nn+t.wP*tn[1]*t.tan[1]<0: tn=tuple(-x for x in tn)
        t.tan=tn
    def step(t,h,**k):
        g=t.g; p0=dict(g.p); T,tp,tz=t.tan; val=(T*t.U).sum()/t.nn+t.wP*tp*g.p[t.par]+h; pn=g.p[t.par]+h*tp
        g.set(**{t.par:pn,'z0':g.p['z0']+h*tz}); r=t.solve(t.U+h*T,[(T/t.nn,{t.par:t.wP*tp},val)],**k)
        if r is None or g.T_()<=0: g.set(**p0); return False
        t.U=r; t.k+=1; t.tangent(); return True
    def to(t,v,**k):  # natural step
        g=t.g; p0=dict(g.p); g.set(**{t.par:v}); r=t.solve(t.U,[(0*t.w,{t.par:1.},v)],**k)
        if r is None: g.set(**p0); return False
        t.U=r; return True
    def rec(t,x=''):
        d=t.g.info(t.U); d['z0']=t.g.p['z0']; d['rh']=t.g.p['rh']; s='%d %s %s'%(t.k,fmt(d),x); print(s,flush=True); t.log.write(s+'\n'); t.log.flush(); t.d=d; return d
    def reref(t):
        g=t.g; R=np.r_[g.R,1e9][:,None,None]; w=1/(1+(R/1.5)**4); g.setref(w*t.U+(1-w)*(g.Ur if g.Ur is not None else g.ads())); t.gauge(); r=t.solve(t.U,[(0*t.w,{t.par:1.},g.p[t.par])],itmax=12)
        if r is None: print('reref solve failed'); return False
        t.U=r; ot=t.tan; t.tan=None; t.tangent()
        if ot is not None and ot[1]*t.tan[1]<0: t.tan=tuple(-x for x in t.tan)
        return True
    def rechart(t,**kw):
        r=rechart(t.g,t.U,**kw); 
        if r is None: return False
        h,V=r; h.set(T=t.g.p['T']); h.setref(rechart(t.g,t.g.Ur if t.g.Ur is not None else t.g.ads(),**kw)[1]); old=(t.g,t.U,t.w,t.val,t.nn); t.g=h; t.nn=h.ny*h.nt; t.U=V; t.gauge(); r=t.solve(V,[(0*t.w,{t.par:1.},h.p[t.par])],itmax=10)
        if r is None: t.g,t.U,t.w,t.val,t.nn=old; return False
        ot=t.tan; t.U=r; t.tan=None; t.tangent()
        if ot is not None and ot[1]*t.tan[1]<0: t.tan=tuple(-x for x in t.tan)   # valid away from folds
        return True
def rechart(g,U,rh=None,sg=None,dl=None,ep=None,nt=None,ny=None):
    rh=rh or g.p['rh'];sg=sg or g.sg;dl=dl or g.dl;ep=ep or g.ep;nt=nt or g.nt;ny=ny or g.ny
    r0,b0=g.p['rh'],g.p['b']; kap=(1+3*r0**2-b0)/(2*r0); b=1+3*rh**2-2*rh*kap; h=HN(nt,ny,g.De,g.q,rh,b,g.p['z0'],g.p['a'],ep,sg,dl,g.n_)
    R1=h.R; k=(3*rh)**2; e1=R1-rh; w_=1/(1+e1**2/k); Ro=R1*(1+(r0/rh-1)*w_); dR=1+(r0/rh-1)*(w_-R1*2*e1/k*w_**2)
    if dR.min()<.2: return None
    e=(e1*r0/rh+R1*(r0/rh-1)*(w_-1))/g.sg; yo=np.sqrt(np.maximum(e/(1+e),0)); 
    # angular interpolation: same c, C_old from c
    tt=g.ep**2; q=(1-h.c)/(1+h.c)/tt; Co=(1-q)/(1+q); n=g.nt; w=np.array([1/np.prod(2*(g.C[i]-np.delete(g.C,i))) for i in range(n)]); W=np.empty((nt,n))
    for i in range(nt):
        d=Co[i]-g.C
        if np.abs(d).min()<1e-14: W[i]=0; W[i,np.abs(d).argmin()]=1
        else: L=w/d; W[i]=L/L.sum()
    V=np.einsum('ij,kjf->kif',W,U); hh=5; ye=np.r_[-g.y[:hh][::-1],g.y]; Ve=np.concatenate([V[:hh][::-1],V]); O=np.empty((ny,nt,nf))
    for i in range(ny-1):
        k=np.clip(np.searchsorted(ye,yo[i])-4,0,len(ye)-8); O[i]=np.tensordot(fornberg(yo[i],ye[k:k+8],0)[:,0],Ve[k:k+8],1)
    f=lambda R,r,b:(1-r/R)*(1+R*R+r*R+r*r-b*r/R); c=h.c[None]; N1=lambda R,r:(1+R*R*(1-c*c))/(np.sqrt(1+R*R)+R*c)+(r/R)**6*R*c
    A,B=Ro[:,None],R1[:,None]; fo,fn=f(A,r0,b0),f(B,rh,b); yn=h.y[:-1,None]; Yo=yo[:,None]; J=dR[:,None]
    O[:-1,:,0]*=fo*N1(A,r0)**2/(1+A*A)/(fn*N1(B,rh)**2/(1+B*B)); O[:-1,:,1]*=J**2*fn/fo; O[:-1,:,2]*=(A/B)**2; O[:-1,:,4]*=(A/B)**2; O[:-1,:,3]*=Yo*A/np.sqrt(fo)*J/(yn*B/np.sqrt(fn)); O[:-1,:,5]*=(Yo/yn)**2; O[:-1,:,6]*=((1+A*A)/(1+B*B))**(-(g.De-1)/2)
    O[-1]=h.bdy(); return h,O
def run(t,h,hmax,nmax,stop=lambda d:False,rr=2,tmax=1e9,track_rh=True):
    t0=time.time(); 
    if t.tan is None: t.tangent()
    while t.k<nmax and time.time()-t0<tmax:
        if t.step(h): 
            d=t.rec('h %.3f tp %.2e'%(h,t.tan[1])); h=min(h*1.5,hmax); t.g.save(t.U,t.name+'_last.pkl'); t.g.save(t.U,t.name+'_k%d.pkl'%t.k)
            if stop(d): return 'stop'
            if t.k%rr==0:
                ok=True
                H=np.sqrt(.5*(d['H2'][0]+d['H2'][1])); H1=np.sqrt(d['H1'][0]); r=t.g.p['rh']
                sc=(t.d0 if hasattr(t,'d0') else None)
                want=d['rp']/t.s
                if track_rh and abs(want/r-1)>.04: ok=t.rechart(rh=r*np.clip(want/r,.85,1.18)); print(' rechart' if ok else ' rechart failed',flush=True)
                t.reref()
        else:
            h/=3
            if h<1e-4: print('stuck'); return 'stuck'
    return 'done'
if __name__=='__main__':
    f,rp,zc,dl,nt,ny,out=sys.argv[1],*map(float,sys.argv[2:5]),int(sys.argv[5]),int(sys.argv[6]),sys.argv[7]; d=pickle.load(open('../cl-heavy/'+f,'rb'))
    g,U=seed(d,8.,8.,rp,nt,ny,zc=zc,dl=dl); g.setref(U); t=Track(g,U,'T',out); w=t.w; r=g.newton(U,free='z0',con=(w,0.,t.val),itmax=16,verb=1,cap=.3); assert r is not None
    t.U=r; t.rec('seeded'); g.save(r,out+'_seed.pkl')
