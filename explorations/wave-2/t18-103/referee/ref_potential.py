"""Referee's own check, written from the printed potentials before opening the
authors' folder.  Quartic part of the left-right potential as literal matrix
traces, minimised over all 20 real field directions on the unit sphere."""
import numpy as np
from scipy.optimize import minimize
S2=np.array([[0,-1j],[1j,0]])
ORDER=['l1','l2','l3','l4','r1','r2','r3','r4','a1','a2','a3']
def fields(x):
    c=(x[:10]+1j*x[10:])/np.sqrt(2)
    P=np.array([[c[0],c[1]],[c[2],c[3]]])
    L=np.array([[c[4]/np.sqrt(2),c[5]],[c[6],-c[4]/np.sqrt(2)]])
    R=np.array([[c[7]/np.sqrt(2),c[8]],[c[9],-c[7]/np.sqrt(2)]])
    return P,L,R
def V4(x,k):
    P,L,R=fields(x); d=lambda M:M.conj().T; t=np.trace
    Pt=S2@P.conj()@S2
    N=t(d(P)@P).real; T=t(Pt@d(P)); nL=t(L@d(L)).real; nR=t(R@d(R)).real
    tL=t(L@L); tR=t(R@R)
    v=k['l1']*N**2+2*k['l2']*(T**2).real+k['l3']*abs(T)**2+k['l4']*N*2*T.real
    v+=k['r1']*(nL**2+nR**2)+k['r2']*(abs(tL)**2+abs(tR)**2)+k['r3']*nL*nR
    v+=k['r4']*2*(tL*np.conj(tR)).real
    v+=k['a1']*N*(nL+nR)+k['a2']*2*T.real*(nL+nR)
    v+=k['a3']*(t(P@d(P)@L@d(L))+t(d(P)@P@R@d(R))).real
    return v
def mk(**kw):
    k=dict.fromkeys(ORDER,0.0); k.update(kw); return k
def minimise(k,n=40,seed=0,mask=None):
    rng=np.random.default_rng(seed); best=(9e9,None)
    mask=np.ones(20) if mask is None else np.asarray(mask,float)
    f=lambda y:(lambda x:V4(x,k)/ (x@x)**2)(y*mask)
    for _ in range(n):
        r=minimize(f,rng.normal(size=20),method='L-BFGS-B',options=dict(maxiter=600))
        if r.fun<best[0]: best=(r.fun,r.x*mask/np.linalg.norm(r.x*mask))
    return best
def reduced(k,nx=400,nw=181,noL=False):
    """Independent second route: min over orbit variables.  At fixed (xi,omega)
    the triplet part is minimised on a grid of eta1, eta2 and the L/R split."""
    best=9e9;arg=None
    xi=np.linspace(0,1,nx)[:,None]; w=np.linspace(0,np.pi,nw)[None,:]
    f=k['l1']+(2*k['l2']*np.cos(2*w)+k['l3'])*xi**2+2*k['l4']*xi*np.cos(w)
    s=np.sqrt(1-xi**2)
    et=np.linspace(0,1,21); sp=np.array([0.]) if noL else np.linspace(0,1,41)
    for e1 in et:
      for e2 in et:
        for p in sp:       # p = left share
            q=1-p
            g=k['r1']*(p*p+q*q)+k['r2']*(e1**2*p*p+e2**2*q*q)+(k['r3']-2*abs(k['r4'])*e1*e2)*p*q
            z=lambda e:0.5*(1-np.sign(k['a3'])*s*np.sqrt(1-e*e))
            h=k['a1']+2*k['a2']*xi*np.cos(w)+k['a3']*(p*z(e1)+q*z(e2))
            # min over c in[0,1] of c^2 f + c(1-c)h+(1-c)^2 g
            den=f+g-h; c=np.where(np.abs(den)>1e-15,(2*g-h)/(2*np.where(den==0,1,den)),0)
            c=np.clip(np.nan_to_num(c),0,1)
            v=c*c*f+c*(1-c)*h+(1-c)**2*g
            v=np.minimum(np.minimum(v,f),g)
            m=v.min()
            if m<best: best=m; i=np.unravel_index(v.argmin(),v.shape); arg=(xi[i[0],0],w[0,i[1]],e1,e2,p,c[i] if c.shape==v.shape else None)
    return best*4,arg   # V4/(sum of |field|^2)^2 is this/4, and 4*V4/|x|^4 on the 20-real-field sphere
