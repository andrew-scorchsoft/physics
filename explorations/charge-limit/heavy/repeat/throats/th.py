from dt import *
def cT(P):
    """arclength 'tangent' that holds the angle averaged ln Q1 on the innermost ring fixed and leaves a free"""
    v=np.zeros((P.nR,P.nc,7)); v[0,:,0]=P.wt/2*P.nrm(); return (v.reshape(-1),0.)
def sol(P,u,a,q2,L,itmax=14,verb=False): return arck(P,u,a,q2,cT(P),0.,'a',L,itmax=itmax,verb=verb)
def mref(P,u,a,q2,L):
    old_=P.refu.copy(); n=0; cap=.5
    while n<30:
        tg=P.smooth(u); lag=np.abs(tg-old_)[...,:5].max(); st=min(1.,cap/max(lag,1e-9)); w=old_+st*(tg-old_); P.setref(w,direct=True); r=sol(P,u,a,q2,L,itmax=10); n+=1
        if r[3]:
            u,a=r[0],r[1]; old_=w
            print('  mref %d solves, step %.2f of lag %.2f'%(n,st,lag),flush=True); return u,a,True
        else:
            cap=min(cap,lag)/2; L.fac=None
            if cap<.02: break
    P.setref(old_,direct=True); print('  mref stuck lag %.2f'%np.abs(tg-old_).max(),flush=True); return u,a,False
def newP(P,W0,eps,hs,nc): B=mk(P,int(round(np.arcsinh(1/eps)/hs))+8,nc,W0,eps); return B
def surg(P,u,B,Rc,dl,sl=None):
    """stretch the throat by a factor e^dl in R: inner part moved in, outer part unchanged; B concentric with P"""
    wt=P.wt/2; lR=np.log(P.R); lo,hi=np.log(1.5*Rc),np.log(.45); m=(lR>lo+.2*(hi-lo))&(lR<hi-.2*(hi-lo)); m=m if m.sum()>4 else (lR>lo)&(lR<hi); av=np.einsum('k,ikf->if',wt,u); sl=[np.polyfit(lR[m],av[m,f],1)[0] if f in (0,1,3,4) else 0. for f in range(7)] if sl is None else sl
    lam0=np.log(B.R); x=np.clip((hi-lam0)/(hi-lo+dl),0,1); sg=x**3*(10-15*x+6*x*x); Ro=np.exp(lam0+dl*sg); d=dl*sg; v=P.interp(u,np.repeat(np.minimum(Ro,1.),B.nc),np.tile(B.c,B.nR)).reshape(B.nR,B.nc,7); 
    for f in (0,1,3,4): v[...,f]-=sl[f]*d[:,None]
    v[...,2]*=np.exp((1-sl[1])*d)[:,None]; v[...,5]*=np.exp(-.5*sl[0]*d)[:,None]; v[-1,:,:5]=0; return v,sl
def march(P,u,a,q2,tag,hs=.055,nc=44,dl=.3,nmax=40,k0=0,dlmax=1.,ef=.5,lmin=1e-6,rlag=.7):
    H=[]; L=LU(); k=k0; rf=P.refu.copy()
    def put(P,u,a):
        W0,Rc,lm=geom(P,u,q2); d=rep(P,u,a,q2,'%s #%d W0/Rc=%.2f Rc=%.3e tl=%.0e nR=%d'%(tag,k,W0/Rc,Rc,dtails(P,u),P.nR)); d.update(Rc=Rc,lm=lm,W0=W0,nR=P.nR,nc=P.nc,hs=hs); H.append(d); json.dump(H,open(tag+'.json','w'),default=float); save('s_%s_%03d.npz'%(tag,k),P,u,a,q2,u0=u,a0=a-.01); return W0,Rc
    # carry to the requested resolution
    W0,Rc,_=geom(P,u,q2); B=newP(P,0. if abs(W0)<.6*Rc else W0,ef*Rc,hs,nc); v=mv(P,u,B); w=mv(P,rf,B); w[...,5:]=0; B.setref(w,direct=True); r=sol(B,v,a,q2,L,20); print('start',r[3],flush=True); assert r[3]
    P,u,a=B,r[0],r[1]; W0,Rc=put(P,u,a); k+=1
    while k<k0+nmax:
        t=time.time(); B=newP(P,0.,ef*Rc*np.exp(-dl),hs,nc); v,sl=surg(P,u,B,Rc,dl); s3=(sl[1]+sl[3]+sl[4])/3; w,_=surg(P,P.refu,B,Rc,dl,[sl[0],s3,0,s3,s3,0,0]); w[...,2]=0; w[...,5:]=0; B.setref(w,direct=True); L=LU(); r=sol(B,v,a,q2,L)
        if not r[3]:
            print('  reject dl=%.3f'%dl,flush=True); dl/=2
            if dl<.02: print('STUCK'); break
            continue
        P,u,a=B,r[0],r[1]; ch=np.abs(u-v)[...,:2].max(); lag=np.abs(P.smooth(u)-P.refu)[...,:5].max(); W0,Rc,_=geom(P,u,q2)
        if abs(W0)>.6*Rc:
            B=newP(P,W0,ef*Rc,hs,nc); v=mv(P,u,B); w=mv(P,P.refu,B); w[...,5:]=0; B.setref(w,direct=True); L=LU(); r=sol(B,v,a,q2,L)
            if r[3]: P,u,a=B,r[0],r[1]; lag=9
            else: print('  recentre failed')
        for _ in range(4):
            if lag<rlag: break
            u,a,ok=mref(P,u,a,q2,L); lag=np.abs(P.smooth(u)-P.refu)[...,:5].max()
        W0,Rc=put(P,u,a); print('  dl %.2f change %.2f lag %.2f slopes %s time %.0f'%(dl,ch,lag,np.round(sl,3)[:5],time.time()-t),flush=True); k+=1; dl=min(dlmax,dl*(1.5 if ch<.8 else .8 if ch>2 else 1.))
        if H[-1]['lm']<lmin: break
if __name__=='__main__':
    f,tag=sys.argv[1:3]; opt=opts(sys.argv[3]); P,u,a,q2,z=load(f); march(P,u,a,q2,tag,**opt)
