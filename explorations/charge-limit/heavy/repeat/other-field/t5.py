from sv import *
# n=3: check scalar-free linear limit against the exact potential A_t=(1+z)/((1+z)^2+r^2)^{3/2}, then scalar-free branch + linear onset charge
import sys
n=float(sys.argv[1]); nw,ns=int(sys.argv[2]),int(sys.argv[3]); P=P2(nw=nw,ns=ns,n=n,Dl=8.,s0=-4.,s1=7.,kap=5.,sc=.4,L=.9,sP=.4)
u,ok=P.newton(P.vac(),1e-3,0.,hair=False); s=P.s[:,None]; w=P.w[None]; rho=np.exp(s); z=rho*w; r2=rho**2*(1-w**2)
if n==3: ex=1e-3*(1+z)/((1+z)**2+r2)**1.5*rho; print('linear test rel err',np.abs(u[...,5]-ex).max()/np.abs(ex).max())
prev=None
for a in [float(x) for x in sys.argv[4].split(',')]:
    g=u if prev is None else u+(u-prev[0])*(a-prev[1])/(prev[1]-prev[2]) if prev[2] is not None else u
    un,ok=P.newton(g,a,0.,hair=False); 
    if not ok: print('fail',a); break
    prev=(u,a,prev[1] if prev else None) if False else prev; u=un; P.setref(None)
    e,V=P.qmin(u,near=(1.1*8)**2); print('a',a,'qmin/qW %.5f'%(np.sqrt(np.sort(e)[0])/8)); rep(P,u,a,1.,'free')
