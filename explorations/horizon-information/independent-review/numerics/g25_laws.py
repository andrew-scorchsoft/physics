"""G25: explicit constitutive laws near the supremum (lambda<=1) and one law for lambda>1.
The low-field part is built from kappa itself on a log-x grid; everything else (u,h,q,f,
horizons, growth factor) is then obtained by quadrature and checked, not assumed."""
import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.optimize import brentq
def step(t):
    t=np.clip(t,1e-12,1-1e-12); return 1/(1+np.exp(np.clip(1/t-1/(1-t),-700,700)))
class Law:
    def __init__(S,lam,A,B,x0,wid,n=400001):
        # high-field law h*=A x - B sqrt x + 3-lam for x>=x0 ; kappa = Maxwell 1 -> const s -> kappa*
        S.lam=lam; us=lambda x:A-B/2/np.sqrt(x); hs=lambda x:A*x-B*np.sqrt(x)+3-lam; ks=lambda x:B/4/np.sqrt(x)/us(x)
        lx=np.linspace(np.log(x0)-14,np.log(x0),n); S.x=np.exp(lx); d=lx[1]-lx[0]; l0=lx[-1]
        def build(s):
            k1=ks(S.x); a=step((lx-(lx[0]+3))/wid); b=step((lx-(l0-1.5*wid))/wid)
            k=(1-a)*1+a*s; k=(1-b)*k+b*np.where(np.isfinite(k1),k1,s)
            I=cumulative_simpson(k,dx=d,initial=0.); u=us(x0)*np.exp(I-I[-1]); h=cumulative_simpson(u*S.x,dx=d,initial=0.)+u[0]*S.x[0]/2
            return k,u,h
        S.target=hs(x0); g=lambda s:build(s)[2][-1]-S.target
        S.s=brentq(g,1e-9,1-1e-9,xtol=1e-14); S.k,S.u,S.h=build(S.s); S.lx=lx
        S.us,S.hs,S.ks,S.x0=us,hs,ks,x0
    def __call__(S,x):
        x=np.asarray(x,float); l=np.log(x); lo=x<S.x[0]; hi=x>=S.x0
        u=np.interp(l,S.lx,S.u); h=np.interp(l,S.lx,S.h); 
        u=np.where(lo,S.u[0]*x/S.x[0],u); h=np.where(lo,S.u[0]*x*x/S.x[0]/2,h)
        with np.errstate(all='ignore'): return np.where(hi,S.us(x),u),np.where(hi,S.hs(x),h)
    def report(S,Q,name,H=1.):
        xx=np.geomspace(S.x[0]/10,1e6*S.x0,200001); u,h=S(xx); W=S.lam+h; P=xx*u-h-S.lam
        kn=np.gradient(np.log(u),np.log(xx)); 
        r=np.r_[0,np.geomspace(1e-7,1e4 if S.lam==0 else 60.,400001)]; W_=S(Q/r[1:]**2)[1]+S.lam; q=np.r_[S.us(1e30),r[1:]**2*W_]; q[0]=q[1]
        # q -> A Q at r=0; integrate (rf)'=1-q with rf=0 at 0
        rf=np.r_[0,np.cumsum((1-(q[1:]+q[:-1])/2)*np.diff(r))]; f=rf[1:]/r[1:]
        c=np.where(np.diff(np.sign(f))!=0)[0]; roots=[r[1:][i]-f[i]*(r[1:][i+1]-r[1:][i])/(f[i+1]-f[i]) for i in c]
        X1=np.exp(brentq(lambda l:np.exp(l)*float(S(np.exp(l))[0])-1,-30,30)); D=1-float(S(X1)[1])
        return dict(name=name,s=S.s,kappa=(kn.min(),kn.max(),S.k.min(),S.k.max()),u_min=u.min(),DEC=(W-abs(P)).min(),SECfield=(xx*u-h).min(),roots=roots,f=f,r=r[1:],Delta=D,mass_end=(r[-1]*(1-f[-1])/2))
def show(d,al,b,Rh):
    # growth factor by integrating the clock geodesic (energy alpha) through the numerically built lapse
    f=lambda r:np.interp(r,d['r'],d['f'])
    s=solve_ivp(lambda T,r:[-np.sqrt(max(al*al-f(r[0]),0))],(0,1e3),[Rh*(1-1e-6)],events=[type('e',(),{'__call__':lambda s,T,r:r[0]-1e-6,'terminal':True})()],rtol=1e-9,atol=1e-12)
    L=np.exp(s.t[-1]); print(d['name'],'s=%.4f kappa(FD) in [%.4g,%.6f] min u %.3g min(W-|P|) %.2e min(xu-h) %.1e roots'%(d['s'],d['kappa'][0],d['kappa'][1],d['u_min'],d['DEC'],d['SECfield']),np.round(d['roots'],6),'lapse err %.1e'%np.max(abs(d['f']-(al**2-(b-d['r'])**2))[(d['r']<Rh)&(d['r']>1e-3)])); return L
if __name__=='__main__':
    for lam in (0.,.5,.9):
        Rs=1/(3-lam)
        for e in (.1,.01,.001):
            R=Rs*(1-e); al=.5-R; Sx=Law(lam,1+R-R*R,2.,R**-2,.2*e); d=Sx.report(1.,'lam=%g R/R*=%g'%(lam,1-e)); L=show(d,al,.5,R)
            print('     L=%.5f  supremum %.5f  fixed-law bound %.5f'%(L,(3-lam)/(1-lam),(3-lam+d['Delta'])/(1-lam+d['Delta'])))
    lam=1.; 
    for e in (.1,.01): R=.5*(1-e); al=.5-R; Sx=Law(lam,1+R-R*R,2.,R**-2,.02); d=Sx.report(1.,'lam=1 R=%g'%R); L=show(d,al,.5,R); print('     L=%.4f fixed-law bound %.4f'%(L,(2+d['Delta'])/d['Delta']))
    for lam in (1.05,1.5):
        j=.9*min(.5,1/(2*lam-1))**.5; S=Law(lam,1+j*j,4*j,.98/j**2,.01)
        for al in (.1,.01,.002):
            Q=1-al*al; b=j*np.sqrt(Q); d=S.report(Q,'ONE law lam=%g Q=%.6f'%(lam,Q)); L=show(d,al,b,b-al); print('     L=%.3f b/alpha=%.3f expected roots %.6f %.6f'%(L,b/al,b-al,b+al))
