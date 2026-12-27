# 1+1 evolution of the spherical model (global AdS4, charged scalar Delta, charge q). r=tan x, gauge A_x=0, N(boundary)=1. fully constrained; see REPORT for equations.
import os; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, sys, time
from toy import *
def cum(f,dx):  # 4th order cumulative integral on the half-offset grid x_i=(i+1/2)dx, starting from 0 with f even (mirror ghosts)
    g=np.r_[f[1],f[0],f,2*f[-1]-f[-2],3*f[-1]-2*f[-2]]; # integral between nodes i-1 and i : (-f[i-2]+13f[i-1]+13f[i]-f[i+1])/24
    n=len(f); I=(-g[0:n+1]+13*g[1:n+2]+13*g[2:n+3]-g[3:n+4])[:n]/24*dx
    I[0]*=.5; return np.cumsum(I)
class Evo:
    def __init__(s,n,De,q,mu): s.n,s.De,s.q,s.m2,s.mu=n,De,q,De*(De-3),mu; s.dx=np.pi/2/n; s.x=(np.arange(n)+.5)*s.dx; s.t2=np.tan(s.x)**2; s.r=np.tan(s.x); s.c=np.cos(s.x); s.sn=np.sin(s.x)
    def d(s,f,par):  # derivative; parity par at the centre, zero at boundary with same parity (f ~ rho^8)
        g=np.r_[par*f[2],par*f[1],par*f[0],f,par*f[-1],par*f[-2],par*f[-3]]; 
        return (-g[0:-6]+9*g[1:-5]-45*g[2:-4]+45*g[4:-2]-9*g[5:-1]+g[6:])/60/s.dx
    def con(s,p,P):
        F=s.d(p,1); W=np.abs(F)**2+np.abs(P)**2; dx=s.dx; lN=cum(2*s.sn*s.c*W,dx); tot=lN[-1]+s.sn[-1]*s.c[-1]*W[-1]*dx; lN-=tot; N=np.exp(lN)
        Q=-2*s.q*cum(s.t2*(p.conj()*P).imag,dx); a=Q**2/2/s.sn**2+s.m2*s.t2*np.abs(p)**2/s.c**2+s.t2*W; M=cum(N*a,dx)/N; 
        B=s.c**2*(1+s.r**2-2*M/s.r)   # B=f cos^2 x
        i=cum(N*Q/s.sn**2,dx); A=s.mu-(i[-1]+N[-1]*Q[-1]*dx/2-i); return F,N,Q,M,B,A
    def rhs(s,p,P):
        F,N,Q,M,B,A=s.con(p,P); G=B*N*F
        # (1/t2) d(t2 G) = dG + 2G/(sin cos)
        dp=B*N*P+1j*s.q*A*p; dP=s.d(G,-1)+2*G/(s.sn*s.c)-N*s.m2*p/s.c**2+1j*s.q*A*P; dp[s.c<.04]=0; dP[s.c<.04]=0; return dp,dP
    def diss(s,f,e):
        g=np.r_[f[2],f[1],f[0],f,f[-1],f[-2],f[-3]]; return e/64/s.dx*(g[0:-6]-6*g[1:-5]+15*g[2:-4]-20*g[3:-3]+15*g[4:-2]-6*g[5:-1]+g[6:])
    def step(s,p,P,dt,e=.2):
        def R(p,P): a,b=s.rhs(p,P); return a+s.diss(p,e),b+s.diss(P,e)
        k1=R(p,P);k2=R(p+dt/2*k1[0],P+dt/2*k1[1]);k3=R(p+dt/2*k2[0],P+dt/2*k2[1]);k4=R(p+dt*k3[0],P+dt*k3[1])
        return p+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]),P+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
    def K(s,p,P):
        F,N,Q,M,B,A=s.con(p,P); f=B/s.c**2; r=s.r; S=F*s.c**2; PP=P*s.c**2; ab=f*(np.abs(S)**2-np.abs(PP)**2); E2=(Q/r**2)**2; m=s.m2*np.abs(p)**2
        box=r*(3-E2-2*m)+(1-f)/r; Ric=-12+4*ab+8*m; R2=Ric+4*box/r-2*(1-f)/r**2; tt=f*(np.abs(S)**2+np.abs(PP)**2)/2; tr=f*(PP*S.conj()).real
        TF=4*r*r*(2*tt**2-2*tr**2); return R2**2+8/r**2*(box**2/2+TF)+4*((1-f)/r**2)**2
def star(p0,De,q,x,A0=None):
    # lowest root by scanning near a guess
    gr=np.linspace(1.,1.5,400) if A0 is None else np.linspace(A0-.004,A0+.004,17); c=[]
    for i,g in enumerate(gr):
        c.append(cls(shoot(p0,g,De,q),De))
        if i and c[-1]==-1 and c[-2]!=-1: break
    A0=find(p0,De,q,gr[i-1],gr[i]); s=shoot(p0,A0,De,q,dense=True); d=data(p0,A0,De,q); y=s.y; k=np.argmin(np.where(y[0]>0,np.abs(y[0]),9)); rc=s.t[k]; r=np.tan(x); lh=y[3+2][k]; 
    k0=np.argmin(np.where(s.t>rc*.8,9,0)); 
    rj=.75*rc; Y=s.sol(np.minimum(np.maximum(r,1e-4),rj)); C=Y[0]*np.ones_like(r); C[r>rj]*=(rj/r[r>rj])**De
    # smooth tail: replace by (cos x)^De law matched at rj including 1+r^2
    C[r>rj]=s.sol(rj)[0]*((1+rj**2)/(1+r[r>rj]**2))**(De/2); 
    f=np.where(r>rj,0,Y[4]); N=np.sqrt(np.exp(Y[5]-lh)); At=Y[2]/np.exp(lh/2); mu,Q,M=d['mu'],d['Q'],d['M']
    out=r>rj; f[out]=1+r[out]**2-2*M/r[out]+Q**2/r[out]**2; At[out]=mu-Q/r[out]; N[out]=1
    P=-1j*q*At*C/(f*N)/np.cos(x)**2; return C.astype(complex),P,d,A0
