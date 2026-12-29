"""Closed forms (method 1). hbar=c=1, kappa=8 pi G. P=(w,k) timelike, s=w^2-k^2, frame n=(1,0,0,0).
Rate per volume, time and d^4P/(2pi)^4 = sum over channels of (kernel N) x (spectral strength W).
N = (1/4)[ G D2 G^T + kappa^2 D2^-1 ]: metric noise + decoherence, with the trade-off saturated.
model: 'cov' eq (7), 'A' eq (C1), 'C' eq (C8)."""
import numpy as np
pi=np.pi
def kernels(w,k,al,be,c1,kap,model):
    s=w*w-k*k
    NT=1/(al*s*s)+kap**2*al/4                       # helicity +-2
    if model=='cov': a1=al+0*s
    else: a1=al*(w*w+c1*k*k)/s                      # helicity +-1
    NV=1/(a1*s*s)+kap**2*a1/4
    q=2*al*(1+c1)*w*w*k*k/s**2 if model=='A' else 0*s
    K22=al+q*2/3.; K00=al-3*be+q/3.; K20=q*np.sqrt(2)/3
    # x2: X00/(k^2/s)=2/sqrt6, x0: 1/sqrt3  => q v v^T with v=(sqrt(2/3),1/sqrt3)
    det=K22*K00-K20**2
    N22=(4*(K00/det)/s**2+kap**2*K22)/4             # helicity 0 of spin 2
    N00=(1*(K22/det)/s**2+kap**2*K00)/4             # spin 0
    return NT,NV,N22,N00
def W_photon(s): return s*s/(8*pi)/5                # per spin-2 channel; no spin 0
def W_dirac(s,m):
    b=np.sqrt(np.maximum(1-4*m*m/s,0))
    return b**3*s*s/(16*pi)*(1+8*m*m/(3*s))/5, b**3*s*m*m/(12*pi)
def dens_photon(w,k,*a):
    NT,NV,N22,_=kernels(w,k,*a); return W_photon(w*w-k*k)*(2*NT+2*NV+N22)
def dens_dirac(w,k,m,*a):
    NT,NV,N22,N00=kernels(w,k,*a); W2,W0=W_dirac(w*w-k*k,m); return W2*(2*NT+2*NV+N22)+W0*N00
