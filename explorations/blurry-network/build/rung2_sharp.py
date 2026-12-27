"""Rung 2. Add up one observer's whole-number readings N(t) (rung1 C, massless field, smearing width 1).
Clock = weighted sum of readings, ticks tau apart. Relative spread = sd/mean.
Two methods: (i) Wick theorem in time, (ii) two-particle momentum integral."""
import numpy as np
from scipy import integrate, special
qq,pp,k=.25,.125,2*np.sqrt(np.pi)/(4*2**1.5); lam=np.sqrt(pp/qq); nbar=1/np.sqrt(np.pi)-.5
assert abs(np.sqrt(qq*pp)/k-.5-nbar)<1e-12
def I(m,t):   # int_0^inf p^m exp(-2p^2+ipt) dp, exact: Faddeeva function plus integration by parts
    t=np.atleast_1d(t).astype(float); i0=np.sqrt(np.pi/8)*special.wofz(t/np.sqrt(8)); i1=(1+1j*t*i0)/4; i2=(i0+1j*t*i1)/4
    return (i0,i1,i2,(2*i1+1j*t*i2)/4)[m]
def cov(t):
    a,b,c=I(1,t),I(2,t),I(3,t)
    return ((lam*a)**2*2+2*(1j*b)**2+2*(-1j*b)**2+2*(c/lam)**2).real/(4*k*k)
def var_time(g,tau):
    n=len(g); r=np.correlate(g,g,'full')[n-1:]; c=np.concatenate([cov(tau*np.arange(i,min(i+500,n))) for i in range(0,n,500)])
    return r[0]*c[0]+2*(r[1:]*c[1:]).sum()
def var_mom(g,tau):
    # pair creation: density over s=p+q
    # u integral at fixed s: p q exp(-2p^2-2q^2) (lam - pq/lam)^2
    y,wy=np.polynomial.legendre.leggauss(60)
    ns=max(400,int(15*tau*len(g))); edges=np.linspace(0,12,ns//10+1); yy,ww=np.polynomial.legendre.leggauss(12)
    s=((edges[1:]+edges[:-1])[:,None]/2+(edges[1:]-edges[:-1])[:,None]/2*yy).ravel(); ws=((edges[1:]-edges[:-1])[:,None]/2*ww).ravel()
    p=s[:,None]*(y+1)/2; q=s[:,None]-p
    dens=(p*q*np.exp(-2*p*p-2*q*q)*(lam-p*q/lam)**2)@wy*s/2*2/(4*k*k)
    j=np.arange(len(g)); gh=np.concatenate([np.abs(np.exp(1j*np.outer(s[i:i+400],tau*j))@g)**2 for i in range(0,len(s),400)])
    return (dens*gh*ws).sum()
print("var of one reading: Wick %.6f, thermal formula n(n+1) %.6f"%(cov(0)[0],nbar*(nbar+1)))
print("sharp-edged sum of n ticks, spacing tau: relative spread (Wick | momentum), fitted power")
for tau in (0.5,4.,10.):
    out=[]
    for n in (10,40,160,640,2560):
        g=np.ones(n); a=np.sqrt(var_time(g,tau))/n/nbar; b=np.sqrt(var_mom(g,tau))/n/nbar if n<=640 else np.nan
        out.append((n,a,b))
    pw=np.log(out[-1][1]/out[-2][1])/np.log(4)
    print(f" tau={tau}: "+"; ".join(f"n={n}: {a:.5f}|{b:.5f}" for n,a,b in out)+f"; power in n {pw:.3f}; spread*sqrt(n)={out[-1][1]*np.sqrt(out[-1][0]):.4f}")
print("smooth Gaussian window of length L (sd), spacing tau: relative spread, power in L")
for tau in (0.5,2.,4.):
    out=[]
    for L in (8,16,32,64,128):
        t=tau*np.arange(-int(7*L/tau),int(7*L/tau)+1); g=np.exp(-t*t/2/L/L); g/=g.sum()
        out.append((L,np.sqrt(abs(var_time(g,tau)))/nbar,np.sqrt(var_mom(g,tau))/nbar if L<=32 else np.nan))
    print(f" tau={tau}: "+"; ".join(f"L={L}: {a:.3e}|{b:.3e}" for L,a,b in out)+f"; last power {np.log(out[-1][1]/out[-2][1])/np.log(2):.2f}")
print("4-D region of size L (Gaussian weight): relative spread of int(1+phi) against L")
for m in (0,.5):
    f=lambda L: np.sqrt(integrate.quad(lambda p:p*p/np.hypot(p,m)*np.exp(-L*L*(2*p*p+m*m)),0,20/L)[0]/(4*np.pi**2)) 
    v=[f(L) for L in (1,2,4,8)]; print(f" m={m}:",[f"{z:.2e}" for z in v]," powers",[f"{np.log2(v[i+1]/v[i]):.2f}" for i in range(3)])
print(" sprinkling of density 1: spread = V^(-1/2) ~ L^-2 exactly")
