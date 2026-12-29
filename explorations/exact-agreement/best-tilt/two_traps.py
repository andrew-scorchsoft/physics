"""Test 4. Two examples that kill wrong definitions of the speed.
(a) Undone pulses (referee 2's example): old rule has a tiny tilt limit, the cut family has none, matching two-time speed 0.
(b) Flattened Chern insulator, H = h/|h|: bulk speed 0, but H cut to a half-plane has a moving edge mode."""
import numpy as np
from scipy.linalg import eigh
rng=np.random.default_rng(3)
# (a) single-particle matrices, layers e,o,o^-1,e^-1, one full swap (angle pi/2) per unit time, linear pulse
N=48; L=4; M=N//L
def layer(par,ang,c):
    U=np.eye(N)
    for i in range(par,N-1,2):
        if i>=c: U[i:i+2,i:i+2]=[[np.cos(ang),-np.sin(ang)],[np.sin(ang),np.cos(ang)]]
    return U
seq=[(0,1),(1,1),(1,-1),(0,-1)]
def W(t,c):                       # evolution 0 -> t with everything left of c removed
    U=np.eye(N); t=t%4            # one full period is exactly the identity, with or without the cut
    for n in range(int(t)+1):
        p,s=seq[n%4]; U=layer(p,s*np.pi/2*min(1,t-n),c)@U
    return U
def Ucut(T):
    U=W(T[0],0)
    for j in range(1,M): U=W(T[j],j*L)@W(T[j-1],j*L).T@U
    return U
far=0
for r in range(300):
    T=rng.uniform(0,1000,M); j=rng.integers(0,M); P=T.copy();P[j]+=1e-5;Q=T.copy();Q[j]-=1e-5
    h=(Ucut(P)-Ucut(Q))/2e-5@Ucut(T).T; z=np.where(np.abs(h).max(1)>1e-6)[0]
    if len(z): far=max(far,j*L-z.min(),z.max()-((j+1)*L-1))
print("(a) clocks independent and random in [0,1000]: furthest an advance reaches outside its block of 4:",far,"sites; equal clocks correct:",np.abs(Ucut(np.full(M,2.7))-W(2.7,0)).max()<1e-13)
# (b)
Nx=72; K=512; kx=2*np.pi*np.arange(K)/K
def chain(ky,m=1.0):
    d=np.array([np.sin(kx),np.sin(ky)+0*kx,m+np.cos(kx)+np.cos(ky)]); d/=np.sqrt((d**2).sum(0))
    f=np.fft.ifft(d,axis=1); H=np.zeros((2*Nx,2*Nx),complex); s=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    i=np.arange(Nx); D=(i[:,None]-i[None])%K
    for a in range(3): H+=np.kron(f[a][D],s[a])
    return H
# m=1 with these signs is gapped with Chern number +-1 (|d| >= 1 is checked)
g=np.meshgrid(kx,kx); print("(b) smallest |h| in the zone:",np.sqrt(np.sin(g[0])**2+np.sin(g[1])**2+(1+np.cos(g[0])+np.cos(g[1]))**2).min().round(3))
Ky=128; kys=2*np.pi*(np.arange(Ky)+.5)/Ky; L=12; Mb=Nx//L
bulk={}; edge=[]; tail={d:np.zeros(3) for d in (0.1,10,1000)}; ev={}
for ky in kys:
    H=chain(ky); w,v=eigh(H)
    e=[w[i] for i in range(len(w)) if abs(w[i])<0.95 and (np.abs(v[:Nx,i])**2).sum()>.5]; edge.append(e[0] if len(e)==1 else np.nan)
    eigs=[eigh(H[2*j*L:,2*j*L:]) for j in range(Mb)]
    for d in tail:
        Kj=H.copy(); Kj[2*L:,2*L:]=0; X=Kj
        for j in range(1,Mb):
            w2,v2=eigs[j]; E=(v2*np.exp(-1j*w2*d*L))@v2.conj().T; c=2*j*L; X[c:]=E@X[c:]; X[:,c:]=X[:,c:]@E.conj().T
        tail[d]=np.maximum(tail[d],[np.linalg.norm(X[2*(L+n):],2) for n in (12,24,48)])
    ev[ky]=(w,v)
edge=np.array(edge); dv=np.gradient(edge,kys); print("    edge band after the cut: fastest slope |dE/dky| =",np.nanmax(np.abs(dv)).round(2),"; found at",np.isfinite(edge).sum(),"of",Ky,"momenta")
r=np.minimum(np.arange(K),K-np.arange(K)); f=np.zeros(K)
for ky in kys[::8]:
    d=np.array([np.sin(kx),np.sin(ky)+0*kx,1+np.cos(kx)+np.cos(ky)]); d/=np.sqrt((d**2).sum(0)); f=np.maximum(f,np.abs(np.fft.ifft(d,axis=1)).max(0))
print("    bulk exp(-iHt) = cos t - iH sin t: largest entry at 12,24,48 sites for ANY t:"," ".join(f"{f[n]:.0e}" for n in (12,24,48)))
print("    slab clocks, block 12: tail of an advance 12,24,48 sites past the cut")
for d in tail: print(f"      tilt {d}: "+" ".join(f"{t:.0e}" for t in tail[d]))
print("    half-plane, start on the edge site: furthest |y| with amplitude above 0.02 after time t (window 128, so t kept small)")
for t in (0,5,10,20,30):
    A=np.array([((v*np.exp(-1j*w*t))@v.conj().T)[:12,:2] for w,v in ev.values()]); a=np.fft.fft(A*1.0,axis=0)/Ky; a=np.abs(a).max((1,2)); y=np.fft.fftfreq(Ky,1/Ky); s=np.abs(y)[a>.02].max(); print(f"      t={t}: {int(s)}")
