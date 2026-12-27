# Charged Delta=8 scalar on a FIXED static background (AdS or the fold solution). 4th order FD in s=-ln R, theta; RK4. phi = cos(theta)^8 u.
import os; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,time,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
class Wave:
    def __init__(s,ns,nt,bg=None,Rmin=.2,Rmax=30.,q=8.,cfl=.9,fine=None,al=0.):
        # radial coordinate x: ln R = X(x), uniform or clustered at the star
        g=3; s.g=g; s.ns,s.nt=ns,nt; s.dt_=1/nt; v=(np.arange(-g,nt+g)+.5)*s.dt_; tm=(lambda v:np.pi/2*np.sinh(al*v)/np.sinh(al)) if al else (lambda v:np.pi/2*v); th=tm(v); tp=(np.pi/2*al*np.cosh(al*v)/np.sinh(al) if al else np.pi/2+0*v)[g:-g][None]; tpp=(np.pi/2*al**2*np.sinh(al*v)/np.sinh(al) if al else 0*v)[g:-g][None]
        a,b=np.log(Rmin),np.log(Rmax); 
        if fine: x0,w,A=fine; Y=np.linspace(a,b,40001); d=1+A/(1+((Y-x0)/w)**2); c=np.r_[0,np.cumsum((d[1:]+d[:-1])/2)]; from scipy.interpolate import CubicSpline as CS; sp=CS(c/c[-1],Y); X=sp(np.linspace(0,1,ns)); Xp=sp(np.linspace(0,1,ns),1)
        else: X=np.linspace(a,b,ns); Xp=0*X+(b-a)
        s.dx=1/(ns-1); s.X=X; s.gh=np.exp(8*(X[1]-X[0])*np.arange(-g,0)) if bg is not None else np.zeros(g); R=np.exp(X)[:,None]; s.R=R; T=th[g:-g][None]; s.th=T; O=np.ones((ns,nt)); S,C=np.sin(T),np.cos(T); t=S/C
        def coef(X,T):  # hij inverse for (lnR,theta), lnS' , prefactor
            if bg is None: o=np.ones(np.broadcast(X,T).shape); return o,o,0*o,o*(-X),o
            P=[p.ev(X,T) for p in bg.sp]; D=P[1]*P[2]-P[3]**2*np.sin(T)**2; hst=P[3]*np.sin(T)/D   # h_{lnR,th}=-h_{s,th}=+Q3 sin
            Q4=bg.q4.ev(X,T); return P[2]/D,P[1]/D,-hst,.5*np.log(P[0]*Q4*D)-X,P[0]
        XX=np.broadcast_to(X[:,None],O.shape); TT=np.broadcast_to(T,O.shape); e=1e-4
        hr,hh,hm,ls,Q0=coef(XX,TT); d1=lambda f:(f(XX+e,TT),f(XX-e,TT)); 
        p,m=coef(XX+e,TT),coef(XX-e,TT); dR=[(i-j)/2/e for i,j in zip(p,m)]; 
        ta=TT.copy(); p,m=coef(XX,np.abs(TT+e)),coef(XX,TT-e); dT=[(i-j)/2/e for i,j in zip(p,m)]
        # TT+e may pass pi/2 on finest grids: splines extrapolate by clipping, error negligible
        Br=dR[0]+dT[2]+hr*dR[3]+hm*(dT[3]+C/S)+2*t*hm; Bt=dR[2]+dT[1]+hm*dR[3]+hh*(dT[3]+C/S)+2*t*hh
        C0=-40/C**2
        w=Q0/R**2; xp=1/Xp[:,None]; xpp=np.gradient(1/Xp,s.dx,edge_order=2)[:,None]*xp   # d/dlnR = xp d/dx
        s.c=dict(rr=w*hr*xp**2,tt=w*hh/tp**2,rt=2*w*hm*xp/tp,r=w*(Br*xp+hr*xpp),t=w*(Bt/tp-hh*tpp/tp**3),o=w*C0); s.dth=tp[0,0]*s.dt_
        s.A=0*O if bg is None else bg.at.ev(XX,TT)/R; s.q=q; s.w=w
        sp=np.sqrt(np.maximum(s.c['rr'],0))/s.dx+np.sqrt(s.c['tt'])/s.dt_; s.dt=cfl/sp.max()*1.6/1.3; s.dt=min(s.dt,2.3*cfl/np.sqrt((-s.c['o']+5.3*(s.c['rr']/s.dx**2+s.c['tt']/s.dt_**2)).max())); s.at=np.unravel_index(sp.argmax(),sp.shape)
    def pad(s,u):
        g=s.g; v=np.zeros((s.ns+2*g,s.nt+2*g),u.dtype); v[g:-g,g:-g]=u; v[:,:g]=v[:,2*g-1:g-1:-1]; v[:,-g:]=v[:,-g-1:-2*g-1:-1]; v[-g:]=v[-g-1]; v[:g]=v[g]*s.gh[:,None]; return v
    def L(s,u,ko=0.):
        g=s.g; v=s.pad(u); c=s.c; dx,dt=s.dx,s.dt_; I=slice(g,-g); f=lambda k:v[g+k:v.shape[0]-g+k,I]; h=lambda k:v[I,g+k:v.shape[1]-g+k]
        ur=(8*(f(1)-f(-1))-(f(2)-f(-2)))/12/dx; ut=(8*(h(1)-h(-1))-(h(2)-h(-2)))/12/dt
        urr=(16*(f(1)+f(-1))-(f(2)+f(-2))-30*u)/12/dx**2; utt=(16*(h(1)+h(-1))-(h(2)+h(-2))-30*u)/12/dt**2
        U=s.pad(ut*0); 
        vt=np.zeros_like(v); vt[g:-g,g:-g]=ut; ft=lambda k:vt[g+k:v.shape[0]-g+k,I]; urt=(8*(ft(1)-ft(-1))-(ft(2)-ft(-2)))/12/dx if s.rt else 0
        return c['rr']*urr+c['tt']*utt+(c['rt']*urt if s.rt else 0)+c['r']*ur+c['t']*ut+c['o']*u
    def ko(s,u,e):
        g=s.g; v=s.pad(u); I=slice(g,-g); f=lambda k:v[g+k:v.shape[0]-g+k,I]; h=lambda k:v[I,g+k:v.shape[1]-g+k]
        return e/64/s.dt*(f(3)+f(-3)-6*(f(2)+f(-2))+15*(f(1)+f(-1))+h(3)+h(-3)-6*(h(2)+h(-2))+15*(h(1)+h(-1))-40*u)
    def step(s,u,p,e=.02):
        iA=1j*s.q*s.A if s.q else 0; R=lambda u,p:(iA*u+p+s.ko(u,e),iA*p+s.L(u)+s.ko(p,e)); d=s.dt
        a=R(u,p); b=R(u+d/2*a[0],p+d/2*a[1]); c=R(u+d/2*b[0],p+d/2*b[1]); f=R(u+d*c[0],p+d*c[1])
        return tuple(x+d/6*(i+2*j+2*k+l) for x,i,j,k,l in zip((u,p),a,b,c,f))
if __name__=='__main__':
    eps=1.9; ex=lambda R,t:(R/(R*R+(eps+1j*t)**2)*2*eps)**8
    for ns,nt in((60,12),(120,24),(240,48)):
        W=Wave(ns,nt,None); W.rt=False; W.q=0; T=6.; n=int(np.ceil(T/W.dt)); W.dt=T/n
        c8=np.cos(W.th)**8; u=ex(W.R,0.)*c8; h=1e-4; p=(ex(W.R,h)-ex(W.R,-h))/2/h*c8; t0=time.time()
        # exact solution carries phi=c^8 u with u independent of theta; add a second source shifted along r for a genuine 2D test
        for k in range(n): u,p=W.step(u,p)
        c8=np.cos(W.th)**8; E=np.abs(u-ex(W.R,T)*c8).max(); print('AdS',ns,nt,'dt %.4g steps %d time %.1fs error phi %.2e (phi now %.2e, start %.2e)'%(W.dt,n,time.time()-t0,E,np.abs(ex(W.R,T)*c8).max(),np.abs(ex(W.R,0)*c8).max()),flush=True)
