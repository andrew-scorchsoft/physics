"""Near-extremal neutral flows: rebuild a fixed potential U(phi) from a chosen profile, then solve again in that potential.
Writes extremal.csv."""
import csv
import numpy as np,sys
from flow import *
from scipy.interpolate import make_interp_spline
from scipy.integrate import solve_ivp,cumulative_simpson
from ident import cs_ident
def recon(n,T,wd,p,tail,s,ue,w0=0.,kap=3.,D=0.):
    d=n+1
    W=lambda t:w0/(np.exp(-(n-1)*(t+T+D))+np.exp(kap*(t+T+D)))
    e=lambda t:np.sqrt(2*n*d*p)*np.exp(s*(t+T))/(1+np.exp(2*s*(t+T)))**.5*(1/(1+np.exp((t+tail)/wd))+ue)*np.sqrt(np.maximum(1-W(t)/d,.02))
    tm=-T-14/s;t=np.linspace(tm,1.,50001);et=e(t);u=et**2/(2*n);w=W(t)
    ci=lambda y:cumulative_simpson(y,x=t,initial=0)
    ph=ci(et)+et[0]/s;lq=ci(u)+u[0]/(2*s);lC=-ci(w)-(w[0]/(n-1));Rl=d*(t)+lC-lq
    R=np.exp(Rl-Rl.max());x=ci(R)+R[0]/d;i0=np.interp(0,t,x);x/=i0;R/=i0;q=np.exp(lq)
    C=R*q*np.exp(-d*t);f=1-x;h=q*q*f;X=n*((u-d)*h-q*q*R);Q2K=w*C*q*np.exp(-(n-1)*t)
    U=X-Q2K*np.exp(2*n*t)/2;Q2=Q2K[0] if w0 else 0.
    return dict(t=t,ph=ph,U=U,K=Q2K/Q2 if w0 else None,Q=np.sqrt(Q2),R=R,C=C,u=u,w=w)
def fun(ph,y,lo,m,sgn):
    ok=np.flatnonzero(ph>m/3)[::10];sp=make_interp_spline(ph[ok],np.log(sgn*y[ok]),k=5);d1=sp.derivative();d2=sp.derivative(2)
    F=lambda p:sgn*np.exp(float(sp(p)))
    F1=lambda p:F(p)*float(d1(p));F2=lambda p:F(p)*(float(d2(p))+float(d1(p))**2)
    return tuple((lambda g,l:(lambda p:l(p) if p<m else g(p)))(g,l) for g,l in zip((F,F1,F2),lo))
def model(n,s,r):
    c=s*(n+1-s)
    U=fun(r['ph'],r['U'],(lambda p:-n*(n+1)-c*p*p/2,lambda p:-c*p,lambda p:-c),2e-2,-1)
    if r['K'] is None:K=one
    else:
        ok=r['ph']>1e-3;K=fun(r['ph'],r['K'],(lambda p:1.,lambda p:0.,lambda p:0.),2e-3,1)
    return dict(n=n,s=s,U=U,K=K)
def go(n,T,wd,p,tail,s,ue,w0=0,hh=1e-3,D=0.,quiet=True):
    r=recon(n,T,wd,p,tail,s,ue,w0,D=D);t=r['t'];ph0=np.interp(0,t,r['ph']);M=model(n,s,r)
    o=row(M,ph0,r['Q'],hh);v=np.interp(0,t,r['R'])/(2*n)
    if o is None:return None
    return dict(n=n,phi_h=ph0,cs2=o['cs2'],cs2_identity=cs_ident(M,ph0,r['Q'])['cs2'],vB2=o['vB2'],bound=o['U'],ratio=o['ratio'],negative_modes=o['neg'])
if __name__=='__main__':
    rows=[go(n,*a,1.,.02) for n in (2,3) for a in [(1.5,.1,.9,.5),(2,.1,.95,.6),(2.5,.1,.98,.7),(2.5,.1,.98,.6)]]
    rows=[r for r in rows if r]
    for r in rows: assert r['negative_modes']==0 and r['ratio']>=1, r
    with open('extremal.csv','w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys());w.writeheader()
        for r in rows: w.writerow({k:(v if isinstance(v,int) else format(float(v),'.6g')) for k,v in r.items()})
    print(len(rows),'near-extremal flows; closest ratio %.4f'%min(r['ratio'] for r in rows))
