"""Referee 1. Strength of links and G4 at FINITE density in our universe, no thin limit and no random numbers.
Interval volumes are exact (overlap of two balls at each time). For x at fixed time and s^2 = D^2-r^2 inside the cone,
mean of q_jk = int_z a^4 V(x,z)^j V(z,y)^k / (flat value V(x,y)^(1+j+k)); then integrate over s^2 with the Poisson window."""
import numpy as np, importlib.util
from math import pi,sqrt
from scipy.special import gammaln
sp=importlib.util.spec_from_file_location('frw',__file__.replace('-thick','-frw')); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
G4=F.G4
def gl(n): x,w=np.polynomial.legendre.leggauss(n); return (x+1)/2,w/2
u1,w1=gl(20)
def vol(a4,t0,t1,s2):
    """volume between two events at conformal times t0<t1 with interval s2 (arrays); int dt a^4(t) * lens(t)"""
    T=t1-t0; d=np.sqrt(np.maximum(T*T-s2,0)); out=0
    e=s2/(T+d)                       # T-d without cancellation; lens for R1 in (e/2, T-e/2), a full ball outside
    def part(lo,hi):
        x=lo[...,None]+(hi-lo)[...,None]*u1; r1=x; r2=T[...,None]-x; dd=d[...,None]; r=np.minimum(r1,r2)
        with np.errstate(divide='ignore',invalid='ignore'): lens=pi*e[...,None]**2*(dd*dd+2*dd*T[...,None]-3*(r1-r2)**2)/(12*dd)
        A=np.where(r<=e[...,None]/2,4*pi/3*r**3,lens); return np.sum(w1*A*a4(t0[...,None]+x),-1)*(hi-lo)
    z=np.zeros_like(T); return part(z,e/2)+part(e/2,T-e/2)+part(T-e/2,T)
def Q(a4,s2,n=26):
    """V(x,y) and G4 mean for x at t=0, y at t=1, interval s2"""
    r=sqrt(1-s2); tau=sqrt(s2); g=1/tau; vr=r/tau
    # rest frame of x->y: time T in (0,tau), radius R<min(T,tau-T), angle mu
    a,wa=gl(n); b,wb=gl(n); m,wm=gl(2*n); tot={k:0. for k in G4}; Vxy=float(vol(a4,np.array(0.),np.array(1.),np.array(s2)))
    for half in(0,1):
        T=tau/2*a+half*tau/2; Rm=np.minimum(T,tau-T)
        TT,B,M=np.meshgrid(T,b,2*m-1,indexing='ij'); R=np.minimum(TT,tau-TT)*B
        W=(wa*tau/2)[:,None,None]*wb[None,:,None]*wm[None,None,:]*2*2*pi*R*R*np.minimum(TT,tau-TT)
        t=g*TT+vr*R*M; sx=TT**2-R*R; sy=(tau-TT)**2-R*R; W=W*a4(t)
        L=vol(a4,np.zeros_like(t),t,sx); U=vol(a4,t,np.ones_like(t),sy)
        for j,k in G4: tot[j,k]+=np.sum(W*(L**j*U**k+L**k*U**j))/2
    return Vxy,{k:tot[k]/Vxy**(1+sum(k)) for k in G4},tot[0,0]/Vxy
flat=lambda t:np.ones_like(t)
if __name__=="__main__":
    base=Q(flat,.05)[1]; b2=Q(flat,.3)[1]; print('flat means agree at two thicknesses (boost check):',max(abs(base[k]/b2[k]-1) for k in G4),' int of a^4 / volume =',Q(flat,.05)[2])
    win=[np.arange(20,160),np.arange(40,160)]; Ns=[1/np.sum(np.exp(gammaln(n+.5)-gammaln(n+1))/sqrt(pi)) for n in win]
    for z in(1,1.1,1.79,2):
        a,D=F.ours(z); a4=lambda t:a(np.clip(t,0,1))**4; ax=1/(1+z); th=F.frw(a)
        grid=np.concatenate([[1e-5,3e-4],np.linspace(.0015,.16,33)]); val=[Q(a4,s) for s in grid]
        V=np.array([v[0] for v in val]); g=np.array([sum(c*v[1][k]/base[k] for k,c in G4.items()) for v in val]); print(' z=%g thin limit: links %.5f G4 %.5f ; G4*R at thickness .001,.003,.01,.03: %s'%(z,th[0],th[2],np.round(np.interp([.001,.003,.01,.03],grid,g)*th[0],4)))
        # field at y from a shell of x at one time: weight a_x^4 r ds^2/2 * sqrt(rho)/(2 pi sqrt 6), over the true a_x^4 D/(2 pi a_x a_y) * 1/2
        for rho in(2e6,5.1e7,1e8,2e8,3e8,5e8,5e9,5e12):   # density in Hubble units, as in the builder's runs
            rr=rho*D**4; s=np.linspace(0,min(.16,60/sqrt(rr*V[0]/grid[0]**2)),20001)+1e-14; r=rr*np.interp(s,grid,V/grid**2)*s*s; G=np.interp(s,grid,g)
            P=[np.exp(np.log(r)[:,None]*n-r[:,None]-gammaln(n+1)).sum(1) for n in win]
            I=lambda f:np.trapezoid(f*np.sqrt(1-s),s)*sqrt(rr)/sqrt(6)*ax
            print('   rho=%.1e | links %.4f | G4, window 20-160 %.4f, window 40-160 %.4f'%(rho,I(np.exp(-r)),I(Ns[0]*P[0]*G),I(Ns[1]*P[1]*G)))
