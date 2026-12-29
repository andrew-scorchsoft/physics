"""Linearised gravity, synchronous (lapse 1, shift 0) formulation. Units 16 pi G = c = hbar = 1.
Lab operation: move mass so the mass-dipole changes by 1 along z, with recoil dipoles -1/2,-1/2 on platforms at z=+-w,
and dress with the COMPACT metric k_zz = M(z) (the double integral of the line density; h_ij = k_ij - delta_ij k/2),
which solves the linear Hamiltonian constraint d_i d_j k_ij = rho exactly and vanishes outside the lab.
theta(t)=J_A.V.S(t).J_B, V = spatial linearised Einstein tensor, S''=-(G V)S (DeWitt kinetic term), S(0)=0,S'(0)=1.
Method 1: TT/conformal split. Method 2: velocity-Verlet of h''=-G V h without any split. Check: Newton multipole sum."""
import numpy as np, scipy.fft as sf
from math import erf
N=96; NX=112; s=1.5; d=28; w=8
x=np.arange(N)-N//2; xx=np.arange(NX)-NX//2; NT=N*N*NX; HF=N//2+1
fft=lambda a:sf.rfftn(a.astype(np.float32),workers=2)   # single precision; half spectrum with weights
g=np.exp(-x**2/(2*s*s)); g/=g.sum()
H=np.array([.5*(1+erf(u/(s*2**.5))) for u in x]); Hs=lambda c:np.array([.5*(1+erf((u-c)/(s*2**.5))) for u in x])
M=-(Hs(0)-.5*Hs(w)-.5*Hs(-w))         # d_z^2 M = -delta'(z)+...  : unit dipole with recoil
gA=np.exp(-(xx+d//2)**2/(2*s*s)); gA/=gA.sum(); gB=np.exp(-(xx-(d-d//2))**2/(2*s*s)); gB/=gB.sum()
kzA=gA[:,None,None]*g[None,:,None]*M; kzB=gB[:,None,None]*g[None,:,None]*M
k1=2*np.pi*np.fft.fftfreq(N); K=np.array(np.meshgrid(2*np.pi*np.fft.fftfreq(NX),k1,np.abs(k1[:HF]),indexing='ij'),dtype=np.float32); wt=np.full(HF,2.); wt[0]=wt[-1]=1; K2=(K**2).sum(0); Km=np.sqrt(K2); K2s=np.where(K2==0,1,K2)
def h_of(kz):
    f=fft(kz); h=np.zeros((3,3,NX,N,HF),np.complex64); h[2,2]=f
    for i in range(3): h[i,i]-=f/2
    return h
hA,hB=h_of(kzA),h_of(kzB)
I=np.eye(3)
def V(h):
    kh=np.einsum('i...,ij...->j...',K,h); tr=np.einsum('ii...',h); kk=np.einsum('i...,i...',K,kh)
    o=.5*K2*h-.5*(np.einsum('i...,j...->ij...',K,kh)+np.einsum('j...,i...->ij...',K,kh))+.5*np.einsum('i...,j...->ij...',K,K)*tr
    for i in range(3): o[i,i]+=.5*kk-.5*K2*tr
    return o
def Gs(p):                              # kinetic: h'=2(pi-1/2 delta tr pi)
    t=np.einsum('ii...',p); o=2*p
    for i in range(3): o[i,i]-=t
    return o
ip=lambda a,b:((np.conj(a)*b).sum((0,1)).real.astype(float)*wt).sum()/NT
VB=V(hB); tr=np.einsum('ii...',VB)
P=-np.einsum('i...,j...->ij...',K,K)/K2s
for i in range(3): P[i,i]+=1
conf=.5*P*tr; TT=VB-conf
cA=ip(hA,conf); wTT=(np.conj(hA)*TT).sum((0,1)).real.astype(float)*wt/NT
def th(t): return cA*t+(wTT*np.where(K2==0,0,np.sin(Km*t)/np.where(K2==0,1,Km))).sum()
G=1/(16*np.pi)
dd=lambda r,z:-G*(1/r**3-3*z*z/r**5)
c={0:1,w:-.5,-w:-.5}
newt=sum(ca*cb*dd(np.hypot(d,za-zb),za-zb) for za,ca in c.items() for zb,cb in c.items())
print("static overlap hA.V.hB (should vanish: labs disjoint)",ip(hA,VB))
print("Newton interaction of the two arrangements: grid conformal part",cA," infinite-space point sum",newt)
h=np.zeros_like(hB); v=hB.copy(); dt=1/3; F=-Gs(V(h)); T=64; ver={}
n=0
mask=1.0
while n*dt<T-1e-9:
    v+=.5*dt*F; h+=dt*v; F=-Gs(V(h)); v+=.5*dt*F; n+=1
    if n%12==0: ver[round(n*dt)]=ip(hA,V(h))
print(" t   t/d   theta/(t U_Newton, infinite space): split      Verlet")
for t in range(4,T+1,4): print(f"{t:3d} {t/d:5.2f} {th(t)/(t*newt):18.6f} {ver[t]/(t*newt):14.6f}")
