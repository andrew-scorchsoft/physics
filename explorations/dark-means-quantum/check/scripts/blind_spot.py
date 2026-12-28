"""Claim 5's blind spot. Free field phi (mass 1) in a 1+1 box, H = xi(x,t):phi^2:, xi = eps*A*cos(kx - w t),
w^2 = k^2 + mu^2: a CLASSICAL random wave. Exact linear mode equations. Below the pair threshold mu < 2 it should
act as nothing on every state; above it, it makes pairs. Quenching the field half-way (somebody interferes) reveals it.
"""
import numpy as np
from scipy.integrate import solve_ivp
Lb=12.;NM=8;n=np.arange(-NM,NM+1);k=2*np.pi*n/Lb;W=np.sqrt(1+k*k);M=len(n)
def bog(mu,q,eps=1e-4,T=30.,stop=None):
    w=np.hypot(mu,2*np.pi*q/Lb)
    Cp=(n[:,None]-n[None]==q)*1.;C0=Cp.T            # e^{iqx}, e^{-iqx} between modes
    def rhs(t,y):
        S=y.reshape(2*M,2*M);A=S[:M];B=S[M:]         # phi_n ~ (a_n + a+_-n), a = A a0 + B a0+ (interaction picture)
        g=eps*np.exp(-t*t/(2*T*T))
        X=(Cp*np.exp(-1j*w*t)+C0*np.exp(1j*w*t))/2/np.sqrt(W[:,None]*W[None])
        ph=np.exp(1j*W*t); P=np.eye(M)[::-1]
        # a_n' = -i e^{iW t} g X (e^{-iWt} a + P e^{iWt} b), b = a+
        U=np.exp(-1j*W*t)[:,None]*A+P@(np.exp(1j*W*t)[:,None]*B)
        f=X@U
        dA=-1j*g*ph[:,None]*f; dB=1j*g*np.conj(ph)[:,None]*(P@f)
        return np.concatenate([dA,dB]).ravel()
    y0=np.eye(2*M,dtype=complex)
    s=solve_ivp(rhs,(-5*T,5*T if stop is None else stop),y0.ravel(),rtol=1e-10,atol=1e-13,method='DOP853')
    S=s.y[:,-1].reshape(2*M,2*M)
    return (abs(S[:M,M:])**2).sum()/eps**2,(abs(S[:M,:M]-np.eye(M))**2).sum()/eps**2
for mu,q,st in ((0.8,1,None),(1.5,0,None),(1.5,2,None),(2*np.hypot(1,2*np.pi*2/Lb),0,None),(1.5,2,0.0)):
    p,s=bog(mu,q,stop=st); print(f"wave mass {mu:.3f}, momentum index {q}, {'whole run' if st is None else 'cut off half-way'}: pairs/eps^2 {p:.2e}   kicks to particles/eps^2 {s:.2e}")
