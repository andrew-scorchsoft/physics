from sv import *
from scipy.optimize import brentq
import json,sys,glob
def hw(X,s,th):
    """centre and half-widths (in s along the axis, in theta) at half maximum of X (ns, n angles)"""
    from scipy.interpolate import make_interp_spline
    ax=np.log(X[:,-1]); f=make_interp_spline(s,ax,k=3); i=ax.argmax(); sf=np.linspace(s[0],s[-1],40001); lk=f(sf); w=(sf>=s[max(i-2,0)])&(sf<=s[min(i+2,len(s)-1)]); im=np.nonzero(w)[0][lk[w].argmax()]; h=lk[im]-np.log(2)
    a=np.nonzero(lk[:im]<h)[0]; b=np.nonzero(lk[im:]<h)[0]; dl=sf[im]-sf[a[-1]] if len(a) else 9.; dr=sf[im+b[0]]-sf[im] if len(b) else 9.
    k=np.log(X[i]); o=np.argsort(th); tt=th[o]; kk=k[o]; m=np.nonzero(kk<ax[i]-np.log(2))[0]; tg=np.interp(-(ax[i]-np.log(2)),-kk[:m[0]+1],tt[:m[0]+1]) if len(m) else 9.
    return sf[im],(dl+dr)/2,tg
def core(P,u,q2):
    d=P.diag(u,q2); s=P.s[2:-2]; th=np.sqrt(2*(1-d['W'])); g=slice(2,-2); A=hw(d['K'][g],s,th); B=hw(1/(-d['gtt'][g]*np.exp(2*s)[:,None]*np.maximum(d['W'],1e-2)[None]**2),s,th)
    sm=B[0] if B[1]<A[1] else A[0]; return sm,min(A[1],B[1]),min(A[2],B[2])
def tails(P,u):
    V=np.polynomial.chebyshev.chebvander(2*P.x-1,P.nw-1); om=[1]*6+[P.c7]; return max(np.abs(np.linalg.solve(V,u[:,:,f].T))[-3:].max()*om[f]/max(1,np.abs(u[:,:,f]).max()*om[f]) for f in range(7))
def newgrid(P,u,q2,res,s0=None,s1=None):
    sm,ds,tg=core(P,u,q2); s0=P.s0 if s0 is None else s0; s1=P.s1 if s1 is None else s1; L=min(1.,max(1.6*ds,.004)); y=min(.36,2.6*tg); kap=brentq(lambda k:np.sqrt(2*k/np.sinh(k))-y,2,40); kap=max(kap,5.)
    tr=np.arcsinh((sm-s0)/L)+np.arcsinh((s1-sm)/L); nw=int(round(res*(14+2.2*kap))); ns=int(round(res*(11*tr+4)))
    B=P2(nw=nw,ns=ns,s0=s0,s1=s1,sc=sm,L=L,kap=kap,p=P.p,n=P.n,Dl=P.Dl,sP=P.sP); B.c7=P.c7; print('  regrid core s=%.4f ds=%.4f th=%.4f -> nw=%d ns=%d L=%.3f kap=%.2f'%(sm,ds,tg,nw,ns,L,kap),flush=True); return B,ds,tg
def rg(A,u,B): v=regrid(A,u,B); return v
def track(P,prev,cur,q2,ds,tag,res=1.,nmax=200,dsmax=3.,tmax=1e9,dlim=.8,K_max=3e6,amax=1e9,shr=.75,every=1,dirn=1,H=None,which='a',k0=0,Jm=1e-2,amin=-1,qlim=None,drop=None,tailtol=1e-4,upd=1,cut=.45,knot=2.5,iso=0.):
    """prev,cur=(u,a) on grid P (if prev None, cur=(u,a,T)). adaptive grid arclength"""
    L=LU(); t0=time.time(); H=[] if H is None else H; 
    P2.cut=cut; P2.knot=knot; P2.iso=iso; P0=P; a0,u0=prev; a,u=cur; P,cd,ct=newgrid(P0,u,q2,res); u0=rg(P0,u0,P); u=rg(P0,u,P); T=None
    def sec(P,u0,a0,u,a): om=P.om()**2; d=(u-u0).reshape(-1); nn=np.sqrt((om*d)@d/P.nrm()+(a-a0)**2); return (d/nn,(a-a0)/nn),nn
    par=lambda a:(a,q2) if which=='a' else (qlim['a'],a)
    P.setref(u); T,nn=sec(P,u0,a0,u,a); aa,qq=par(a); r=arck(P,u,aa,qq,T,0.,which,L); print('  settle',r[1],r[2],r[3],flush=True); 
    if not r[3]: return P,u,a,H
    u=r[0]; a=r[1] if which=='a' else r[2]; T=r[4] ; ds=ds or nn; k=k0; am=a
    while k<k0+nmax:
        aa,qq=par(a); r=arck(P,u,aa,qq,T,ds,which,L,itmax=15); 
        du=(np.abs(r[0]-u)*P.om().reshape(u.shape)/(1+.15*np.abs(u))).max()
        if not r[3] or du>2.5*dlim or ((P.om()**2*r[4][0])@T[0]/P.nrm()+r[4][1]*T[1])<.5:
            ds/=2; print('  reject',r[3],'%.2f'%du,flush=True); L.fac=None
            if ds<1e-4: print(tag,'ARC FAIL',flush=True); break
            continue
        c=(P.om()**2*r[4][0])@T[0]/P.nrm()+r[4][1]*T[1]; u0,a0=u,a; u=r[0]; a=r[1] if which=='a' else r[2]; T=r[4]; aa,qq=par(a)
        sm,cd1,ct1=core(P,u,qq); tl=tails(P,u)
        d=rep(P,u,aa,qq,'%s #%d ds=%.2g T=%+.2e c=%.3f det=%+d kr=%d,%d tl=%.0e core=%.4f,%.4f'%(tag,k,ds,T[1],c,getattr(P,'dsg',0),*L.its,tl,cd1,ct1)); d.update(Ta=T[1],det=getattr(P,'dsg',0),tail=tl,cs=cd1,ct=ct1,nw=P.nw,ns=P.ns); H.append(d); json.dump(H,open(tag+'.json','w'),default=float)
        if k%every==0: save('sol_%s_%03d.npz'%(tag,k),P,u,aa,qq,u0=u0,a0=a0,T0=T[0],T1=T[1],c7=P.c7,ref=P.ref)
        k+=1; am=max(am,a)
        if drop is not None and a<am-drop: print('dropped'); break
        if d['K']>K_max or a>amax or a<amin or time.time()-t0>tmax: break
        if tl>tailtol or cd1<shr*cd or ct1<shr*ct or cd1>cd/shr**2 or abs(sm-P.sc)>1.2*cd1:
            N,cd,ct=newgrid(P,u,qq,res); Told=T; v0,v=rg(P,u0,N),rg(P,u,N); N.setref(v); T,nn=sec(N,v0,a0,v,a); r=arck(N,v,aa,qq,T,0.,which,L)
            if not r[3]: print('regrid settle fail',flush=True); N.setref(v0); r=arck(N,v,aa,qq,T,0.,which,L,itmax=14,verb=True)
            if not r[3]: break
            P=N; u=r[0]; print('  a shift by regrid %.2e'%((r[1] if which=='a' else r[2])-a)); a=r[1] if which=='a' else r[2]; T=r[4]
        elif upd and k%upd==0: P.setref(u)
        ds=min(dsmax,ds*min(1.5,max(.6,dlim/max(du,1e-3))*(1 if c>.8 else .7)))
    return P,u,a,H
def start(f):
    P,u,a,q2=load(f); z=np.load(f); P.c7=float(z['c7']); return P,u,a,q2
if __name__=='__main__':
    f1,f2,tag=sys.argv[1:4]; opt=opts(sys.argv[4]); A0,u0,a0,q2=start(f1); P,u,a,q2=start(f2); u0=rg(A0,u0,P); track(P,(a0,u0),(a,u),q2,None,tag,**opt)
