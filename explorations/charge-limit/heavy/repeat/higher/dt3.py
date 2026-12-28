from disc import *
opts=old.opts
def lapse2(P,u,q2):
    W=(P.X+1j*P.Y).reshape(P.nR,P.nc); z=(P.z0*(1+W[:-1])/(1-W[:-1])).real; d=P.diag(u,q2); return -d['gtt'][:-1]*z**2,d
def geom(P,u,q2):
    """offset of the lapse minimum along the axis (in W) and core radius Rc: where lapse^2, angle averaged, is 4 times the minimum"""
    N,d=lapse2(P,u,q2); wt=P.wt/2; V=lg.legvander(P.y,P.nc-1); ax=np.linalg.solve(V.T,np.array([lg.legvander(np.array([1.,-1.]),P.nc-1)]).squeeze().T); f=N@ax # columns: W=+R, W=-R
    x=np.r_[-P.R[:-1][::-1],P.R[:-1]]; y=np.r_[f[::-1,1],f[:,0]]; ly=np.log(np.maximum(y,1e-30)); t=np.arcsinh(x/P.eps); k=ly.argmin(); k=min(max(k,3),len(t)-4); c=np.polyfit(t[k-2:k+3]-t[k],ly[k-2:k+3],2); tm=t[k]-c[1]/(2*c[0]); W0=P.eps*np.sinh(tm); c4=np.polyfit(t[k-3:k+4]-t[k],ly[k-3:k+4],6); xx=np.linspace(-1,1,4001)*(t[k+1]-t[k]); m=np.exp(np.polyval(c4,xx).min())
    av=np.log(N@wt); i=np.nonzero(av>np.log(4*m))[0]; i=i[i>0][0]; Rc=np.exp(np.interp(np.log(4*m),av[i-1:i+1],np.log(P.R[i-1:i+1]))); return W0,Rc,np.sqrt(m)
def dtails(P,u):
    V=lg.legvander(P.y,P.nc-1); om=[1]*6+[P.c7]; c=[np.abs(np.linalg.solve(V,u[:,:,f].T))[-3:].max(0) for f in range(7)]; 
    for f in (2,): c[f]=c[f]*P.R  # physical weight of the off-diagonal field
    return max(c[f].max()*om[f]/max(1,np.abs(u[:,:,f]).max()*om[f]) for f in range(7))
def save(f,P,u,a,q2,**k): np.savez(f,u=u,a=a,q2=q2,par=np.array([repr(P.par())]),c7=P.c7,refu=P.refu,**k)
def load(f):
    z=np.load(f); P=Disc(**eval(str(z['par'][0]))); P.c7=float(z['c7']); P.setref(z['refu'],direct=True); return P,z['u'],float(z['a']),float(z['q2']),z
def mk(P,nR,nc,W0,eps): 
    B=Disc(nR=nR,nc=nc,z0=P.z0*(1+W0)/(1-W0),eps=eps,p=P.p,n=P.n,Dl=P.Dl,mk=P.mk); B.c7=P.c7; return B
def mv(P,u,B): return B.build(lambda z:P.sample(u,z))
def settle(P,v,a,q2,which,L):
    z=(np.zeros(v.size),1.); P.setref(v); r=arck(P,v,a,q2,z,0.,which,L,itmax=14)
    if r[3]: return r[0]
    print('  homotopy in reference',flush=True); u=v; lam=0.; st=.25; base=v.copy(); base[...,5:]=0; L.fac=None
    P.setref(base,direct=True); r=arck(P,u,a,q2,z,0.,which,L,itmax=14); print('  own ref',r[3],flush=True)
    if not r[3]: return None
    u=r[0]
    while lam<1-1e-9:
        l=min(1.,lam+st); P.setref((1-l)*base+l*P.smooth(u),direct=True); r=arck(P,u,a,q2,z,0.,which,L,itmax=12)
        if r[3]: u=r[0]; lam=l; st*=1.7
        else:
            st/=2; L.fac=None
            if st<.01: return None
    P.setref(u); r=arck(P,u,a,q2,z,0.,which,L,itmax=12); return r[0] if r[3] else None
def moveref(P,u,a,q2,which,L,cap=.5):
    """at fixed (a,q) move the reference metric part of the way towards the angle average of the solution"""
    old_=P.refu.copy(); tg=P.smooth(u); lag=np.abs(tg-old_)[...,:5].max()
    while cap>.02:
        P.setref(old_+min(1,cap/max(lag,1e-9))*(tg-old_),direct=True); r=arck(P,u,a,q2,(np.zeros(u.size),1.),0.,which,L,itmax=10)
        if r[3] and np.abs(r[0]-u)[...,6].max()<.5*np.abs(u[...,6]).max()+1e-12: return r[0],True
        cap/=2; L.fac=None
    P.setref(old_,direct=True); print('  moveref stuck %.2f'%lag); return u,False
def dtrack(P,prev,cur,q2,tag,hs=.055,nc=44,ef=.5,nmax=100,dlim=.8,ds=None,dsmax=3.,K_max=3e6,amax=1e9,drop=None,which='a',afix=None,k0=0,maxlap=0,rlag=.7,direc=None,ximax=2e-3):
    a0,u0=prev; a,u=cur; T=None; H=[]; L=LU()
    par=lambda a:(a,q2) if which=='a' else (afix,a)
    def grid(P,u0,u,qq):
        W0,Rc,_=geom(P,u,qq); eps=min(.3,ef*Rc); nR=int(round(np.arcsinh(1/eps)/hs))+8; B=mk(P,nR,nc,W0,eps); print('  grid z0 %.6f shift %.1e Rc %.5f eps %.5f nR %d nc %d'%(B.z0,W0,Rc,eps,nR,nc),flush=True); return B,mv(P,u0,B),mv(P,u,B),Rc
    def sec(P,u0,a0,u,a): om=P.om()**2; d=(u-u0).reshape(-1); nn=np.sqrt((om*d)@d/P.nrm()+(a-a0)**2); return (d/nn,(a-a0)/nn),nn
    aa,qq=par(a); rf=P.refu; N,v0,v,Rg=grid(P,u0,u,qq); w=mv(P,rf,N); w[...,5:]=0; N.setref(w,direct=True); z=(np.zeros(v.size),1.); r=arck(N,v,aa,qq,z,0.,which,L,itmax=15); print('carried',r[3],flush=True)
    u=r[0] if r[3] else settle(N,v,aa,qq,which,L); P=N; u,ok=moveref(P,u,aa,qq,which,L); r=arck(P,u,aa,qq,z,0.,which,L); T1=r[4]; sg=np.sign((a-a0)*T1[1]) if direc is None else np.sign(T1[1])*direc; T=(sg*T1[0],sg*T1[1]); ds=ds or .1; k=k0; am=a; rep(P,u,aa,qq,tag+' start'); rej=0
    while k<k0+nmax:
        aa,qq=par(a); rold=P.refu.copy(); dref=P.smooth(u+ds*T[0].reshape(u.shape))-P.smooth(u); P.setref(rold+dref,direct=True); r=arck(P,u,aa,qq,T,ds,which,L); du=(np.abs(r[0]-u)*P.om().reshape(u.shape)/(1+.15*np.abs(u))); du[...,2]*=np.minimum(1,P.Y.reshape(P.nR,P.nc)); du=du.max(); om=P.om()**2
        if not r[3] or du>2.5*dlim or ((om*r[4][0])@T[0]/P.nrm()+r[4][1]*T[1])<.5:
            print('  reject ds=%.3g'%ds,r[3],'%.2f'%du,flush=True); ds/=2; P.setref(rold,direct=True); L.fac=None; rej+=1
            if ds<1e-4: print('ARC FAIL'); break
            continue
        c=(om*r[4][0])@T[0]/P.nrm()+r[4][1]*T[1]; u0,a0=u,a; u=r[0]; a=r[1] if which=='a' else r[2]; T=r[4]; aa,qq=par(a); W0,Rc,lm=geom(P,u,qq); tl=dtails(P,u)
        d=rep(P,u,aa,qq,'%s #%d ds=%.2g T=%+.2e c=%.3f det=%+d kr=%d,%d tl=%.0e W0=%.1e Rc=%.5f'%(tag,k,ds,T[1],c,getattr(P,'dsg',0),*L.its,tl,W0,Rc)); d.update(Ta=T[1],det=getattr(P,'dsg',0),tail=tl,Rc=Rc,lm=lm,nR=P.nR,nc=P.nc); H.append(d); json.dump(H,open(tag+'.json','w'),default=float)
        save('s_%s_%03d.npz'%(tag,k),P,u,aa,qq,u0=u0,a0=a0,T0=T[0],T1=T[1]); k+=1; am=max(am,a)
        if (drop and a<am-drop) or d['K']>K_max or a>amax or lm<maxlap: print('stop'); break
        zz=(np.zeros(u.size),1.)
        if abs(W0)>.55*Rc or Rc<.8*Rg or Rc>1.6*Rg:
            rf=P.refu; N,v0,v,Rg=grid(P,u0,u,qq); w=mv(P,rf,N); w[...,5:]=0; N.setref(w,direct=True); L=LU(); r=arck(N,v,aa,qq,zz if v.size==u.size else (np.zeros(v.size),1.),0.,which,L,itmax=12)
            if not r[3]: print('  carried ref failed, direct',flush=True); w=settle(N,v,aa,qq,which,L)
            else: w=r[0]
            if w is None: print('regrid fail'); break
            P=N; u=w
        dr=np.abs(P.smooth(u)-P.refu)[...,:5].max(); print('  ref lag %.2f'%dr,flush=True)
        for _ in range(1):
            if dr<=rlag: break
            u,ok=moveref(P,u,aa,qq,which,L); dr=np.abs(P.smooth(u)-P.refu)[...,:5].max()
            if not ok: break
        x2=np.abs(P.diag(u,qq)['xi2'][:-1]).max(); print('  after ref lag %.2f xi2 %.1e'%(dr,x2),flush=True)
        if x2>ximax: print('  GAUGE BAD stop'); break
        zz=(np.zeros(u.size),1.); r=arck(P,u,aa,qq,zz,0.,which,L); T1=r[4]
        if not r[3]: print('tangent fail'); break
        # sign from the scalar-invariant part (Q7) of the last step and the parameter
        dv=(T[1]*T1[1]); T=T1 if dv>0 else (-T1[0],-T1[1]); 
        if abs(T1[1])<.02: print('  small T, sign by parameter only')
        ds=min(dsmax,ds*min(1.5,max(.6,dlim/max(du,1e-3))*(1 if c>.8 else .7)))
    return P,u,a,H
def from_old(f1,f2,nR=90,nc=44,eps=.1):
    o=[]; 
    for f in (f1,f2): P0,u0,a,q2=old.load(f); o.append((P0,u0,a))
    P0,u,a=o[1]; d=P0.diag(u,q2); g=np.log(-d['gtt'][5:-5,-1]*np.exp(2*P0.s[5:-5])); k=g.argmin(); s0=P0.s[5+k]; P=Disc(nR=nR,nc=nc,z0=np.exp(s0),eps=eps,Dl=P0.Dl,n=P0.n); P.c7=.02; us=[P.build(sample_old(p,v)) for p,v,_ in o]
    v=[]
    for i in (0,1):
        P.setref(us[i]); w,ok=newt(P,us[i],o[i][2],q2,verb=False,itmax=40,damp=.1); print("conv",ok,o[i][2],np.abs(w[...,6]).max()); assert ok; v.append(w)
    return P,(o[0][2],v[0]),(o[1][2],v[1]),q2
if __name__=='__main__':
    f1,f2,tag=sys.argv[1:4]; opt=opts(sys.argv[4])
    if f1=='-': P,u,a,q2,z=load(f2); prev=(float(z['a0']),z['u0']); P,p,c=P,prev,(a if opt.get('which','a')=='a' else q2,u)
    else: P,p,c,q2=from_old(f1,f2)
    dtrack(P,p,c,q2,tag,**opt)
