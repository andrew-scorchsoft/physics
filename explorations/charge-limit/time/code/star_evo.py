# hold the static hair fixed as a test field on the fold background: how well does the grid keep a zero-frequency solution, and at what cost?
from wave import *; from rays import *
f=sys.argv[1]; bg=Opt(f); d,g=load(f); U=d['U']; i=slice(1,-1); o=np.argsort(np.log(g.R[i])); x=np.log(g.R[i])[o]; th=g.th[::-1]
mk=lambda F,kx=5:RectBivariateSpline(x,np.r_[-th[:5][::-1],th],np.concatenate([F[:,:5][:,::-1],F],1),kx=kx,ky=5)
bg.q4=mk(U[i][o][:,::-1,4]); bg.at=mk(U[i][o][:,::-1,5]); z=np.cos(th); z[-1]=1; u0=U[i][o][:,::-1,6]/z**1.; 
# u=phi/z^8=Q6/z ; at z=0 use the neighbouring limit by even extrapolation
u0[:,-1]=(4*u0[:,-2]-u0[:,-3])/3; us=mk(u0)
T=float(sys.argv[2]); amp=float(sys.argv[3]); print(f,'a=%.4f T=%g amp=%g'%(d['a'],T,amp),flush=True)
for a in sys.argv[4:]:
    ns,nt=map(int,a.split('x')); W=Wave(ns,nt,bg,Rmin=.1,Rmax=20.,fine=(np.log(1.88),.25,3.),al=float(os.environ.get('AL','3.2'))); W.rt=True; X=np.broadcast_to(W.X[:,None],(ns,nt)); TT=np.broadcast_to(W.th,X.shape); c8=np.cos(W.th)**8
    u=us.ev(X,TT)*c8*(1+amp)+0j; res=W.L(u)+(W.q*W.A)**2*u; p=-1j*W.q*W.A*u; r0=np.abs(res).max(); ph0=np.abs(u).max(); u00=u.copy(); n=int(np.ceil(T/W.dt)); W.dt=T/n; t0=time.time(); dl=np.diff(W.X).min(); print(' grid',a,'min d(lnR) %.4f, dtheta %.4f, dt %.2e at lnR=%.2f th=%.2f, steps %d, initial static residual %.2e (phi max %.4f)'%(dl,W.dth,W.dt,W.X[W.at[0]],W.th[0,W.at[1]],n,r0,ph0),flush=True)
    for k in range(n):
        u,p=W.step(u,p)
        if (k+1)%max(1,n//10)==0: print('   t=%.2f max|phi| %.5f  max|phi-phi0| %.2e  wall %.0fs'%((k+1)*W.dt,np.abs(u).max(),np.abs(u-u00).max(),time.time()-t0),flush=True)
        if not np.isfinite(u).all(): print('blew up',k*W.dt); break
