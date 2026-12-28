"""Referee 4. The theorem with a cosmological constant, on an EXACT solution.   Run: python referee-4-desitter.py   (2 s)
Lam = 3 (H = 1): ds2 = -dt2 + a^2 sum e^{2 b_i} dx_i^2, b_i' = e s_i/a^3, s = (1,1,-2), a^3 = e^{3t} - (e^2/4) e^{-3t}.
To first order in e this is a pure l = 2 electric wave on de Sitter. Ball: tips on x = 0 at t_p, t_q; edge radius R in the background.
The cones are integrated ray by ray from the exact metric; E = A - (3/R^2 - Lam) V4. No use of the slide or of the shear-field relation."""
import numpy as np
from scipy.optimize import brentq
n=40; w,ww=np.polynomial.legendre.leggauss(n); xg,wg=np.polynomial.legendre.leggauss(40)
s=np.array([1.,-2.])                    # (x=y direction, z direction)
def scale(t,e):
    # a'^2/a^2 = 1 + e^2 (1+1+4)/(6 a^6) = 1 + e^2/a^6  =>  X = a^3: X' = 3 sqrt(X^2 + e^2), X = |e| sinh(3t + c); choose X -> e^{3t} as e -> 0
    X=np.exp(3*t)-e*e/4*np.exp(-3*t)
    # b' = e/X  => b/e = int dt/X = (1/3e) ln[(2e^{3t}-e)/(2e^{3t}+e)]
    z=np.exp(3*t); b=np.log((2*z-e)/(2*z+e))/3 if e else 0*z
    return X**(1/3),b
def chk():
    t,e,h=.3,.2,1e-4; X=lambda t:scale(t,e)[0]**3; b=lambda t:scale(t,e)[1]
    return (X(t+h)-X(t-h))/2/h-3*np.sqrt(X(t)**2+e*e),(b(t+h)-b(t-h))/2/h-e/X(t)
def ray(t,tp,q,e):
    """tip at (tp,0), covariant momentum p=(q_rho,q_z) with q_i p_i normalised to unit energy at the tip; returns x(t), u(t) and d x/d angle"""
    a0,b0=scale(tp,e); th=q; hw=(t-tp)/2; T=tp+hw*(1+xg[:,None])
    a,b=scale(T,e); f1,f2=a0*np.exp(b0*s[0]),a0*np.exp(b0*s[1])
    p1,p2=f1*np.sin(th),f2*np.cos(th); d1,d2=f1*np.cos(th),-f2*np.sin(th)
    g1,g2=np.exp(-2*b*s[0])/a**2,np.exp(-2*b*s[1])/a**2
    W2=p1**2*g1+p2**2*g2; W=np.sqrt(W2); dW=(p1*d1*g1+p2*d2*g2)/W; W_=wg[:,None]*np.abs(hw); sg=1
    x=(W_*p1*g1/W).sum(0); z=(W_*p2*g2/W).sum(0); u=(W_/W).sum(0)
    dx=(W_*(d1*g1/W-p1*g1*dW/W2)).sum(0); dz=(W_*(d2*g2/W-p2*g2*dW/W2)).sum(0)
    return x,z,dx,dz,u,p1,p2
def cone(t,cz,tp,e):
    """coordinate radius of the cone of (tp,0) at time t in the coordinate direction cos = cz (arrays), and the ray angle"""
    t=np.broadcast_to(t,cz.shape).astype(float); th=np.arccos(cz)
    target=np.arccos(cz)
    for _ in range(30):
        x,z,dx,dz,*_r=ray(t,tp,th,e); d=np.arctan2(x,z)-target; J=(dx*z-x*dz)/(x*x+z*z); th=th-d/J
        if abs(d).max()<1e-15: break
    x,z,*_r=ray(t,tp,th,e); return np.hypot(x,z),th
from numpy.polynomial import legendre as Le
def geometry(e,tp,tq,R):
    lo,hi=np.full(n,tp+1e-3*(tq-tp)),np.full(n,tq-1e-3*(tq-tp)); f=lambda t:cone(t,w,tp,e)[0]-cone(t,w,tq,e)[0]
    for _ in range(12): m=(lo+hi)/2; y=f(m); lo,hi=np.where(y<0,m,lo),np.where(y<0,hi,m)
    t0,t1=lo,hi; f0,f1=f(t0),f(t1)
    for _ in range(12):
        den=np.where(f1!=f0,f1-f0,1); t2=np.where(f1!=f0,t1-f1*(t1-t0)/den,t1); t0,f0,t1=t1,f1,t2; f1=f(t1)
    ts=t1; r=cone(ts,w,tp,e)[0]
    V=0
    for A,B,tip in ((np.full(n,tp),ts,tp),(ts,np.full(n,tq),tq)):
        for xi,wi in zip(xg,wg):
            t=(A+B)/2+(B-A)/2*xi; V+=wi*(B-A)/2*scale(t,e)[0]**3*cone(t,w,tip,e)[0]**3/3
    V4=2*np.pi*np.sum(ww*V)
    dc=lambda y:Le.legval(w,Le.legder(Le.legfit(w,y,n-1)))*(-np.sqrt(1-w*w))       # d/d(theta)
    sn,cs=np.sqrt(1-w*w),w; dr,dt=dc(r),dc(ts); a,b=scale(ts,e); g1,g2=a*a*np.exp(2*b*s[0]),a*a*np.exp(2*b*s[1])
    x,z=r*sn,r*cs; dx,dz=dr*sn+r*cs,dr*cs-r*sn; q=g1*dx**2+g2*dz**2-dt**2
    area=2*np.pi*np.sum(ww/sn*np.sqrt(q*g1)*x)
    # push: exact expansions and swept volumes for both cones, per unit solid angle at the tip
    c=3/R**2-3; out=[]
    dat={}
    for name,tip in (('p',tp),('q',tq)):
        th=cone(ts,w,tip,e)[1]
        def dens(t,th=th,tip=tip):           # cross-section area per (d ray angle, d phi)
            x,z,dx,dz,u,*_=ray(t,tip,th,e); a,b=scale(t,e); G1,G2=a*a*np.exp(2*b*s[0]),a*a*np.exp(2*b*s[1]); 
            pp=ray(t,tip,th,e); W=np.sqrt(pp[5]**2/G1+pp[6]**2/G2)
            cross=G1*dx**2+G2*dz**2                                  # at fixed t the variation is orthogonal to the ray
            return np.sqrt(cross*G1)*x/np.sin(th),W,pp
        h=1e-4*(tq-tp); D0,W0,pp=dens(ts); dD=(8*(dens(ts+h)[0]-dens(ts-h)[0])-(dens(ts+2*h)[0]-dens(ts-2*h)[0]))/(12*h)
        I=0
        for xi,wi in zip(xg,wg):
            t=(ts+tip)/2+(ts-tip)/2*xi; d_,W_,_=dens(t); I=I+wi*abs(ts-tip)/2*d_/W_
        G1,G2=g1,g2; dat[name]=(D0,W0,dD/D0,I,pp[5]*(1 if name=='p' else -1)/G1,pp[6]*(1 if name=='p' else -1)/G2,G1,G2)
    # future-directed tangents: l_p = (W, p/g), l_q = (W, inward)
    Dp,Wp,tp_,Ip,x1,z1,G1,G2=dat['p']; Dq,Wq,tq_,Iq,x2,z2,_,_=dat['q']
    dot=-Wp*Wq+x1*x2*G1+z1*z2*G2; kap=-1/dot
    gk=Dp*kap*Wq*tq_+c*Ip; gq=Dq*kap*Wp*tp_-c*Iq
    return area-c*V4,area,V4,gk,gq
P2=lambda z:np.sqrt(5/2)*(1.5*z*z-.5)
print('exact-solution check (should be ~0):',*['%.0e'%q for q in chk()])
for tp,tq in ((0.,.5),(0.,1.),(0.,2.)):
    # background: conformal time eta = -e^{-t}; edge at eta = mean, x = half difference
    e1,e2=-np.exp(-tp),-np.exp(-tq); eta,x=(e1+e2)/2,(e2-e1)/2; R=x/(-eta); f=1-R*R
    e0=geometry(0.,tp,tq,R); D2=[];g=[];gg=[]
    for e in (.02,.01):
        a_,b_=geometry(e,tp,tq,R),geometry(-e,tp,tq,R); D2.append((a_[0]+b_[0]-2*e0[0])/(2*e*e)); g.append((a_[3]-b_[3])/(2*e)); gg.append((a_[4]-b_[4])/(2*e))
    E2=(4*D2[1]-D2[0])/3; g=(4*g[1]-g[0])/3; gg=(4*gg[1]-gg[0])/3
    # l has dr = 1 and l.k = -1 gives k dr = -f/2, so a push g along k is a push -(2/f) g per unit radial shift X
    k2=np.sum(ww*P2(w)*g); mv=-2*np.pi*k2**2/(4*f)      # E = -(2/f) g X + (mu/f) X^2 per solid angle, mu = 4
    # -4K on the cone of p: -(1/4) int dOmega int (u-u^2/R) phi'^2 du, phi = -2 u^3 E_rr/sqrt(12), E_ij = H e s_i/a^3, a = a_p(1+u)
    ap=np.exp(tp); enn=1-3*w*w; u=(xg+1)/2*R; wu=wg/2*R; dph=-2/np.sqrt(12)/ap**3*3*u*u/(1+u)**4
    m4K=-.25*2*np.pi*np.sum(ww*enn**2)*np.sum(wu*(u-u*u/R)*dph**2)
    print(f'R = {R:.6f}  (background: A/4piR^2 = {e0[1]/4/np.pi/R**2:.12f})  E2[S0] = {E2:.10f}  edge move = {mv:.10f}  E2 at edge* = {E2+mv:.10f}  -4K = {m4K:.10f}  ratio = {(E2+mv)/m4K:.8f}  push outside l=2: {abs(g-k2*P2(w)).max():.0e}; time push {abs(g+gg).max():.0e}, against a space push of {abs(g).max():.3f}')
