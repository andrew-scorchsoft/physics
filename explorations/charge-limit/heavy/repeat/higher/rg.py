from th import *
from scipy.interpolate import make_interp_spline
def polar(c,s,Y,u):
    q2,q4=np.exp(u[...,1]),np.exp(u[...,3]); m=Y*u[...,2]; return q2*c*c+2*m*c*s+q4*s*s, q2*s*s-2*m*c*s+q4*c*c, (q4-q2)*c*s+m*(c*c-s*s)  # RR, TT, RT (e_T=(-s,c))
def regauge(P,u,q2,hs,nc,ef,full=False,ra=.45,rb=.88):
    """radial relabelling R->R'(R) making the angle-averaged spatial metric isotropic for R<ra; exact coordinate change + interpolation"""
    Y=P.Y.reshape(P.nR,P.nc); a,b,_=polar(P.c,P.sg,Y,u); w=P.wt/2; sg=(.5*np.log(a)-.25*(np.log(b)+u[...,4]))@w; x=np.clip((P.R-ra)/(rb-ra),0,1); sg=sg*(1-x**3*(10-15*x+6*x*x))
    # d ln R'/d ln R = e^sg ; sg even in R, -> 0 at 0
    t=np.arcsinh(P.R/P.eps); k=8; ts=np.r_[-t[:k][::-1],t]; ff=np.r_[np.expm1(sg)[:k][::-1],np.expm1(sg)]; f=make_interp_spline(ts,ff,k=7); T=np.linspace(0,t[-1],20001); R=P.eps*np.sinh(T); g=np.where(R>0,f(T)*P.eps*np.cosh(T)/np.maximum(R,1e-300),0.); g[0]=2*g[1]-g[2] if len(g)>2 else 0; h=T[1]-T[0]; I=np.r_[0,np.cumsum((g[1:]+g[:-1])*h/2)]; I=I-I[-1]  # ln R' = ln R + I
    lnk=make_interp_spline(T,I,k=5); Rc0=geom(P,u,q2)[1]; Rcn=Rc0*np.exp(lnk(np.arcsinh(Rc0/P.eps))); 
    B=newP(P,0.,ef*Rcn,hs,nc)
    # invert: R for each new R'
    lRp=np.log(np.maximum(R[1:],1e-300))+I[1:]; Tn=np.interp(np.log(B.R),lRp,T[1:]); Tn=np.where(np.log(B.R)<lRp[0],np.arcsinh(B.R*np.exp(-I[0])/P.eps),Tn)
    for _ in range(4): Rn=P.eps*np.sinh(Tn); F=np.log(Rn)+lnk(Tn)-np.log(B.R); dF=P.eps*np.cosh(Tn)/Rn*(1+f(Tn)); Tn=np.clip(Tn-F/dF,1e-300,t[-1])
    Rn=P.eps*np.sinh(Tn); Rn[-1]=1.; es=1+f(Tn); es[-1]=1.; d1=Rn/(B.R*es)  # dR/dR'
    rr=np.repeat(Rn,nc); cc=np.tile(B.c,B.nR); v=P.interp(u,rr,cc).reshape(B.nR,nc,7); c,s=B.c,B.sg; R1,R2=Rn[:,None],B.R[:,None]; D=1-R1**2; Dn=1-R2**2; kD=np.where(np.arange(B.nR)[:,None]==B.nR-1,1.,Dn/np.where(D==0,1,D)); S=1-2*R1*c+R1**2; Sn=1-2*R2*c+R2**2
    a,b,m=polar(c,s,R1*s,v); d1=d1[:,None]; q=R1/R2; a,b,m=a*(kD*d1)**2,b*(kD*q)**2,m*kD**2*d1*q; o=v.copy()
    o[...,0]=v[...,0]+2*np.log(S/Sn*kD); o[...,1]=np.log(a*c*c-2*m*c*s+b*s*s); o[...,3]=np.log(a*s*s+2*m*c*s+b*c*c); o[...,2]=((a-b)*c*s+m*(c*c-s*s))/(R2*s); o[...,4]=v[...,4]+2*np.log(kD*q); o[...,5]=v[...,5]*np.sqrt(S/Sn); o[...,6]=v[...,6]*kD**(-P.Dl)*np.sqrt(Sn/S); o[-1,:,:5]=0
    return B,o,Rcn/Rc0
def refreg(P,w):
    """spherical part, with the innermost rings replaced by a least-squares even polynomial so the reference is smooth at the centre"""
    w=P.smooth(w); m=P.R<1.6*P.eps; x=(P.R/P.eps)**2; b=np.clip((np.sqrt(x)-.7)/.8,0,1); b=b**3*(10-15*b+6*b*b)
    for f in (0,1): c=np.polyfit(x[m],w[m,0,f],6,w=np.sqrt(x[m])+.02); y=np.where(m,np.polyval(c,np.minimum(x,2.6)),w[:,0,f]); y=(1-b)*y+b*w[:,0,f]; w[:,:,f]=y[:,None]
    w[:,:,3]=w[:,:,4]=w[:,:,1]; w[...,2]=0; w[...,5:]=0; return w
def surg2(P,u,B,Rc,dl,fr=.5,top=.35,sl=None):
    """stretch the throat by a factor e^dl in R: inner part moved in, outer part unchanged; B concentric with P"""
    wt=P.wt/2; lR=np.log(P.R); lo,hi=np.log(Rc)+fr*np.log(top/Rc),np.log(top); m=(lR>lo+.1*(hi-lo))&(lR<hi-.1*(hi-lo)); m=m if m.sum()>4 else (lR>lo)&(lR<hi); av=np.einsum('k,ikf->if',wt,u); sl=[np.polyfit(lR[m],av[m,f],1)[0] if f in (0,1,3,4) else 0. for f in range(7)] if sl is None else sl
    lam0=np.log(B.R); x=np.clip((hi-lam0)/(hi-lo+dl),0,1); sg=x**3*(10-15*x+6*x*x); Ro=np.exp(lam0+dl*sg); d=dl*sg; v=P.interp(u,np.repeat(np.minimum(Ro,1.),B.nc),np.tile(B.c,B.nR)).reshape(B.nR,B.nc,7); 
    for f in (0,1,3,4): v[...,f]-=sl[f]*d[:,None]
    v[...,2]*=np.exp((1-sl[1])*d)[:,None]; v[...,5]*=np.exp(-.5*sl[0]*d)[:,None]; v[-1,:,:5]=0; return v,sl
def march(P,u,a,q2,tag,hs=.055,nc=44,dl=.3,nmax=40,k0=0,dlmax=1.,ef=.4,lmin=1e-6,amax=1e9,ximax=3e-3,chm=.6,rec=.25,fr=0.,sec=0,fixa=0.):
    H=[]; k=k0; eo=None
    def put(P,u,a,extra=''):
        W0,Rc,lm=geom(P,u,q2); d=rep(P,u,a,q2,'%s #%d W0/Rc=%.2f Rc=%.3e tl=%.0e nR=%d%s'%(tag,k,W0/Rc,Rc,dtails(P,u),P.nR,extra)); d.update(Rc=Rc,lm=lm,nR=P.nR,nc=P.nc,hs=hs); H.append(d); json.dump(H,open(tag+'.json','w'),default=float); save('s_%s_%03d.npz'%(tag,k),P,u,a,q2,u0=u,a0=a-.01); return d
    B,v,f=regauge(P,u,q2,hs,nc,ef); B.setref(refreg(B,v),direct=True); L=LU(); r=sol(B,v,a,q2,L,25); print('start regauge Rc ratio %.3f ok %s'%(f,r[3]),flush=True); assert r[3]; print('  change %.3f'%np.abs(r[0]-v)[...,[0,1,3,4]].max()); P,u,a=B,r[0],r[1]; put(P,u,a); k+=1
    while k<k0+nmax:
        t=time.time(); P1,u1,f=regauge(P,u,q2,hs,nc,ef); W0,Rc,_=geom(P1,u1,q2)
        if abs(W0)>rec*Rc: B=newP(P1,W0,ef*Rc,hs,nc); u1=mv(P1,u1,B); P1=B; pass
        B=newP(P1,0.,ef*Rc*np.exp(-dl),hs,nc); v,sl=surg(P1,u1,B,Rc,dl) if not fr else surg2(P1,u1,B,Rc,dl,fr); B,v,f2=regauge(B,v,q2,hs,nc,ef); f*=f2; v0=v
        if eo is not None:
            eP,e,dl0,Rco,uo=eo; Rcn=geom(B,v,q2)[1]; lr=np.log(B.R); xx=np.clip((lr-np.log(Rcn))/(np.log(.4)-np.log(Rcn)),0,1); Ro=np.minimum(np.exp(lr+(1-xx)*np.log(Rco/Rcn)),1.); rr,cc=np.repeat(Ro,nc),np.tile(B.c,B.nR); en=eP.interp(e,rr,cc).reshape(B.nR,nc,7); on=eP.interp(uo,rr,cc).reshape(B.nR,nc,7); en[...,2]*=(Ro/B.R)[:,None]**3; en[...,5]*=v[...,5]/on[...,5]; en[-1]=0; v=v+min(1.5,dl/dl0)*en
        B.setref(refreg(B,v),direct=True); L=LU(); at=a+fixa*dl; r=sol(B,v,a,q2,L,18) if not fixa else arck(B,v,at,q2,(np.zeros(v.size),1.),0.,'a',L,itmax=18)
        if not r[3]:
            print('  reject dl=%.3f'%dl,flush=True); dl/=2
            if dl<.01: print('STUCK'); break
            continue
        q7=r[0][:-1,:,6]
        if q7.min()*q7.max()<0 and np.abs(q7@(P.wt/2)).max()>0 and min(-(q7@(P.wt/2)).min(),(q7@(P.wt/2)).max())>1e-7:
            print('  node -> reject dl=%.3f'%dl,flush=True); dl/=2
            if dl<.01: print('STUCK'); break
            continue
        P,u,a=B,r[0],(r[1] if not fixa else at); ch=np.abs(u-v)[...,:2].max(); eo=(P,u-v0,dl,geom(P,u,q2)[1],u) if sec else None; lag=np.abs(P.smooth(u)-P.refu)[...,:5].max(); d=put(P,u,a); print('  dl %.2f change %.2f lag %.2f Rc ratio %.3f slopes %s time %.0f'%(dl,ch,lag,f,np.round(sl,3)[:5],time.time()-t),flush=True); k+=1; dl=min(dlmax,dl*(1.5 if ch<chm else .7 if ch>2*chm else 1.))
        if d['xi2']>ximax: print('GAUGE BAD'); break
        if d['lm']<lmin or a>amax: break
if __name__=='__main__':
    f,tag=sys.argv[1:3]; opt=opts(sys.argv[3]); P,u,a,q2,z=load(f); march(P,u,a,q2,tag,**opt)
