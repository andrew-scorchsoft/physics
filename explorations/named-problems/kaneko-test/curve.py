"""Volume-only prediction in Kaneko's set-up. phi=1 on the first layer 0<t<1 (time in l_k) of a diamond, B phi=0 above it, no fit.
phi_bar and the noise obey, with r=a G_reg and density 1/eps:
 g_z(x) = r(x-z) - int_{layer} r(x-y)u(y-z)dy   (response at x to a layer element z; later paths may not re-enter the layer)
 mean m = int_layer g_z dz ;  S(x) = m^2 + eps int_layer g_z^2 dz + eps int_{t_z>1} r(x-z)^2 S(z) dz.
Convolution done in spatial Fourier space. Also the average of phi over a ball of radius rho about the axis and time bin dt.
usage: curve.py kernel eps... (set KZ_CACHE to a scratch folder)"""
import sys,numpy as np; from kernels import *; from green import green,trap,F; import os
Z0=-25.384+3.795j; TM=12.3
def rhat(k):
    fn=os.environ.get("KZ_CACHE","/tmp")+f"/rhat_{k}.npy"
    if not os.path.exists(fn):
        b,a=ba(k); tau=np.arange(1,5201)*.0025; np.save(fn,a*green(tau,b,a,Z0 if k=="BD" else None))
    v=np.load(fn); v=np.r_[v[0],v]; return lambda s2:np.where(s2>0,np.interp(np.sqrt(np.maximum(s2,0)),np.arange(len(v))*.0025,v),0.)
def run(k,eps,balls,h=.025,nz=500,ny=3000,seed=1,kmax=32.,dk=.13):
    rng=np.random.default_rng(seed); b,a=ba(k); r=rhat(k); u=lambda s2:np.where(s2>0,-F(np.sqrt(np.maximum(s2,1e-12)),b)/a,0.)
    def layer(n): t=rng.random(n)**(1/3); d=rng.normal(size=(n,3)); d*=(t*rng.random(n)**(1/3)/np.linalg.norm(d,axis=1))[:,None]; return t,d
    V=np.pi/3; ty,y=layer(ny); tz,z=layer(nz); tz2,z2=ty,y
    s2=lambda t1,x1,t2,x2:np.where(t1[:,None]>t2[None],(t1[:,None]-t2[None])**2-((x1[:,None]-x2[None])**2).sum(-1),-1.)
    U=u(s2(ty,y,tz,z)); J=1-V/ny*(u(s2(ty,y,ty,y)).sum(1))       # J: layer source for the mean
    t=np.arange(int(1/h),int(TM/h)+1)*h; dr=.1; rr=(np.arange(int(TM/dr))+.5)*dr
    m=np.zeros((len(t),len(rr))); D=m.copy()
    for i,T in enumerate(t):
        q=rr<T; X=np.c_[rr[q],0*rr[q],0*rr[q]]; R=r(s2(np.full(q.sum(),T),X,ty,y)); m[i,q]=V/ny*R@J
        g=r(s2(np.full(q.sum(),T),X,tz,z))-V/ny*R@U; D[i,q]=eps*V*(g*g).mean(1)
    ks=(np.arange(int(kmax/dk))+.5)*dk; W=4*np.pi*rr**2*dr*np.sinc(np.outer(ks,rr)/np.pi)      # forward transform on cell mid-points
    src=(m*m+D)@W.T
    lag=np.arange(len(t))*h; dq=.0125; rq=(np.arange(int(TM/dq))+.5)*dq; Wq=4*np.pi*rq**2*dq*np.sinc(np.outer(ks,rq)/np.pi)
    Q=np.array([r(l*l-rq**2)**2 for l in lag])@Wq.T*eps*h
    S=src.copy()
    for i in range(1,len(t)): S[i]+=(Q[i:0:-1]*S[:i]).sum(0)
    filt=np.exp(-(ks*.08)**2/2); inv=ks**2*dk*filt/(2*np.pi**2)
    Srr=np.maximum(S@(inv*np.sinc(np.outer(rr,ks)/np.pi)).T,0); S0=S@inv
    out=dict(t=t,mean=m[:,0],rms=np.sqrt(np.maximum(S0,0)))
    for rho,dt in balls:      # Phi = average of phi over ball rho x bin dt ending at t; var = eps int (h*r)^2 S + self term + layer
        n=max(1,round(dt/h)); kr=ks*rho; ball=3*(np.sin(kr)-kr*np.cos(kr))/kr**3
        rk=np.array([r(l*l-rq**2) for l in lag])@Wq.T*ball; hr=rk@(filt*ks**2*dk/(2*np.pi**2)*np.sinc(np.outer(rr,ks)/np.pi)).T
        hr=np.array([hr[max(0,i-n+1):i+1].sum(0)/n for i in range(len(t))]); vol=4*np.pi*rr**2*dr; inb=rr<rho
        cell=4/3*np.pi*rho**3; Sb=(Srr[:,inb]*vol[inb]).sum(1)/cell; mb=(m[:,inb]*vol[inb]).sum(1)/cell
        mb=np.array([mb[max(0,i-n+1):i+1].mean() for i in range(len(t))])
        # layer part: blurred g_z, points in ball
        pt=rng.normal(size=(300,3)); pt*=(rho*rng.random(300)**(1/3)/np.linalg.norm(pt,axis=1))[:,None]; Lz=np.zeros(len(t))
        for i in range(0,len(t),4):
            tp=t[i]-dt*rng.random(300); gz=r(s2(tp,pt,tz,z))-V/ny*r(s2(tp,pt,ty,y))@U; Lz[i]=eps*V*(gz.mean(0)**2).mean()
        Lz=np.interp(t,t[::4],Lz[::4]); K=hr**2*vol*eps*h
        var=np.array([(K[i:0:-1]*Srr[:i]).sum() for i in range(len(t))])+eps*Sb/(cell*n*h)+Lz
        out[f"mean_{rho:g}"]=mb; out[f"el_{rho:g}"]=np.sqrt(Sb); out[f"sd_{rho:g}"]=np.sqrt(var)
    return out
if __name__=="__main__":
    k=sys.argv[1]; balls=((1.5,.125),)
    for eps in map(float,sys.argv[2:]):
        o=run(k,eps,balls); np.savez(os.environ.get("KZ_CACHE","/tmp")+f"/curve_{k}_{eps:g}.npz",**o); t=o["t"]; print("==",k,"eps",eps)
        print("  window centre | on axis: mean, rms | r<1.5 tube: element rms | average of phi over tube x bin .125: mean, sd, rms")
        w=[]
        for c in np.arange(1.875,12,1.25):
            q=(t>=c-.625)&(t<c+.625); f=lambda x:np.sqrt((o[x][q]**2).mean()); v=[f("mean"),f("rms"),f("el_1.5"),f("mean_1.5"),f("sd_1.5")]; v.append(np.hypot(v[3],v[4])); w.append([c]+v); print("  %6.3f | %.3e %.3e | %.3e | %.3e %.3e %.3e"%tuple(w[-1]))
        w=np.array(w); sl=lambda y,lo,hi:np.polyfit(w[(w[:,0]>lo)&(w[:,0]<hi),0],np.log(y[(w[:,0]>lo)&(w[:,0]<hi)]),1)[0]
        for lab,y in (("tube-average mean",w[:,4]),("element rms",w[:,3]),("tube-average rms",w[:,6])):
            print("  slope of ln %-17s: 3.1-8.1 (n_k=1000) %+.3f ; 3.1-10.6 (n_k=3000) %+.3f ; 6.9-10.6 %+.3f"%(lab,sl(y,3,8.5),sl(y,3,11),sl(y,6,11)))
        last=lambda bad:(lambda j:"never in range" if len(j) and j.max()>len(t)-3 else "%.2f"%t[1+j.max()] if len(j) else "start")(np.where(bad)[0])
        print("  noise > mean for good from t = %s (element, on axis) ; %s (tube average) ; tube-average rms lowest in window %.2f"%(last(o["rms"]**2<2*o["mean"]**2),last(o["sd_1.5"]<abs(o["mean_1.5"])),w[np.argmin(w[:,6]),0]))
        c={.3:1.95,.1:1.5,.03:1.2,.01:1.0}[eps]      # full/volume-only rate ratio measured in q0031/solve for our own L=5 operator
        if k!="BD":
            s={"K5":{.3:.5203,.1:.3342,.03:.1983,.01:.1197},"K7":{.3:.4520,.1:.2867,.03:.1679,.01:.1004}}[k][eps]; y=np.hypot(w[:,4],w[:,5]*np.exp((c-1)*s*(w[:,0]-1)))
            print("  FULL operator, rough (noise x exp((%.2f-1) x %.3f x (t-1))): tube-average slope 3.1-8.1 %+.3f ; 3.1-10.6 %+.3f"%(c,s,sl(y,3,8.5),sl(y,3,11)))
