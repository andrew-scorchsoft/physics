import sys; from dt import *
# solve the same (a,q) in the disc coordinates, then find the fold in q there
f,nc,hs,eps=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); tag=sys.argv[5]
def mkP(P0,u0,q2):
    smp=sample_old(P0,u0); d=P0.diag(u0,q2); g=np.log(-d['gtt'][5:-5,-1]*np.exp(2*P0.s[5:-5])); k=g.argmin()+5; c=np.polyfit(P0.s[k-2:k+3]-P0.s[k],g[k-7:k-2],2); z0=np.exp(P0.s[k]-c[1]/2/c[0]); return smp,z0
P0,u0,a,q2=old.load(f); smp,z0=mkP(P0,u0,q2); P=Disc(nR=int(round(np.arcsinh(1/eps)/hs))+8,nc=nc,z0=z0,eps=eps,n=P0.n,Dl=P0.Dl); u=P.build(smp); P.c7=.02
P.setref(np.concatenate([u[...,:5],0*u[...,5:]],-1),direct=True); print('grid',P.nR,P.nc,'z0',z0); rep(P,u,a,q2,'interp'); L=LU(); Z=(np.zeros(u.size),1.); r=arck(P,u,a,q2,Z,0.,'q2',L,itmax=16,verb=True); assert r[3]; rep(P,r[0],a,q2,'disc'); u=r[0]
r=arck(P,u,a,q2,Z,0.,'q2',L,itmax=12); T=r[4]; ph=lambda t:np.sign(t[0].reshape(u.shape)[:5,:,6].mean()*u[:5,:,6].mean()); T=T if ph(T)>0 else (-T[0],-T[1]); print('q %.7f T %.4f'%(np.sqrt(q2)/P.Dl,T[1]),flush=True)
x=[0.];F=[T[1]];Q=[q2]; h=.04; s=h; best=None
for it in range(12):
    r=arck(P,u,a,q2,T,s,'q2',L,itmax=14)
    if not r[3]: print('fail',s); s=(s+x[-1])/2; continue
    x.append(s);F.append(r[4][1]);Q.append(r[2]); d=P.diag(r[0],r[2]); print('  s %.4f T %+.5f q/qW %.8f K %.6g phi %.5f'%(s,F[-1],np.sqrt(r[2])/P.Dl,d['K'][:-1].max(),np.abs(d['phi']).max()),flush=True); best=r
    if abs(F[-1])<5e-4: break
    s=s-F[-1]*(x[-1]-x[-2])/(F[-1]-F[-2]); s=min(max(s,x[-1]-.3),x[-1]+.3)
print('%s DISC a=%.5f grid %dx%d qc/qW=%.8f'%(tag,a,P.nR,P.nc,np.sqrt(best[2])/P.Dl)); 

def findfold(P,u,a,q2,T):
    L=LU(); r=arck(P,u,a,q2,T,0.,'q2',L,itmax=25,verb=True); assert r[3]; ub,qb,Tb=r[0],r[2],r[4]; x0,f0=0.,Tb[1]; x1=.04; r=arck(P,ub,a,qb,Tb,x1,'q2',L,itmax=14); assert r[3]; f1=r[4][1]
    for it in range(8):
        d=P.diag(r[0],r[2]); print('  s %.4f T %+.5f q/qW %.8f K %.6g'%(x1,f1,np.sqrt(r[2])/P.Dl,d['K'][:-1].max()),flush=True)
        if abs(f1)<3e-3: break
        x=x1-f1*(x1-x0)/(f1-f0); x=min(max(x,x1-.3),x1+.3); r=arck(P,ub,a,qb,Tb,x,'q2',L,itmax=14); assert r[3]; x0,f0,x1,f1=x1,f1,x,r[4][1]
    return r[0],r[2],r[4]
u,q2,T=best[0],best[2],best[4]
for nc2,hs2,eps2 in eval(sys.argv[6]):
    B=Disc(nR=int(round(np.arcsinh(1/eps2)/hs2))+8,nc=nc2,z0=P.z0,eps=eps2,n=P.n,Dl=P.Dl); B.c7=P.c7; v=B.build(lambda z:P.sample(u,z)); w=B.build(lambda z:P.sample(P.refu,z)); w[...,5:]=0; B.setref(w,direct=True)
    t=(B.build(lambda z:P.sample(u+1e-4*T[0].reshape(u.shape),z))-v).reshape(-1)/1e-4; om=B.om()**2; nn=np.sqrt((om*t)@t/B.nrm()+T[1]**2); u,q2,T=findfold(B,v,a,q2,(t/nn,T[1]/nn)); P=B
    print('%s DISC a=%.5f grid %dx%d qc/qW=%.8f'%(tag,a,P.nR,P.nc,np.sqrt(q2)/P.Dl)); rep(P,u,a,q2,'fold')
