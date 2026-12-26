"""Independent checks of contrast loss: full Talbot-Lau interferometer, M=172 kDa, v=160 m/s, uniform-ball shape."""
import numpy as np, time, scipy.fft as sf
from bounds import *
M,v=172.,160.; m=M*1e3*u; xi=L*h/(m*v*d*d); Rb=(3*m/980/4/np.pi)**(1/3)/d
sig=(0.537*M-1.5)*1e-20; pol=4*np.pi*eps0*4.5e-30*(m/mNa)
n0=[8*sig*p*lamL/(np.sqrt(2*np.pi)*h*c*wy*v) for p,wy in zip(P,w)]; phi=-np.sqrt(8/np.pi)*pol*P[1]/(hb*c*eps0*w[1]*v)
B=4;per=256;n=B*per;x=np.arange(n)/per;kap=np.fft.fftfreq(n,1/per)
c2=np.cos(np.pi*x)**2; T1=np.exp(-n0[0]*c2); t2=np.exp((-n0[1]/2+1j*phi)*c2); T3=np.exp(-n0[2]*c2)
O=lambda s:np.where(s<2*Rb,1-.75*s/Rb+(s/Rb)**3/16,0.)
sep=np.abs(x);sep=np.minimum(sep,B-sep)
def vis(I):  # intensity at G3, convolved with T3
    S=np.fft.fft(I)*np.conj(np.fft.fft(T3)); return 2*S[B].real/S[0].real
def dm(kT,steps=60):  # kT: kappa*total time
    D=np.exp(-kT/(2*steps)*(1-O(sep)))[(np.arange(n)[:,None]-np.arange(n)[None])%n]
    ph=np.exp(-1j*np.pi*xi/steps/2*kap**2); H=ph[:,None]*np.conj(ph)[None]
    r=np.diag(T1).astype(np.complex64)*n; H=H.astype(np.complex64);D=D.astype(np.float32);mi=(-np.arange(n))%n
    def prop(r):  # rho(x,x')-> fft over x, ifft over x'
        for _ in range(steps):
            q=sf.ifft(sf.fft(r,axis=0),axis=1)*H; r=sf.ifft(sf.fft(q,axis=1),axis=0)*D
            q=sf.ifft(sf.fft(r,axis=0),axis=1)*H; r=sf.ifft(sf.fft(q,axis=1),axis=0)
        return r
    r=prop(r); r=r*t2[:,None]*np.conj(t2)[None]; r=prop(r); return vis(np.diag(r).real)
def mc(kT,steps=40,real=6000,batch=200,seed=1):
    rng=np.random.default_rng(seed); spec=np.clip(np.fft.fft(O(sep)).real,0,None); amp=np.sqrt(kT/(2*steps)*spec)
    ph=np.exp(-1j*np.pi*xi/steps/2*kap**2); I=[]
    for b in range(real//batch):
        a=np.sqrt(T1)*(rng.normal(size=(batch,n))+1j*rng.normal(size=(batch,n)))
        for arm in range(2):
            for _ in range(steps):
                th=sf.ifft(sf.fft(rng.normal(size=(batch,n)),axis=1)*amp,axis=1).real
                a=sf.ifft(sf.fft(a,axis=1)*ph,axis=1)*np.exp(1j*th); a=sf.ifft(sf.fft(a,axis=1)*ph,axis=1)
            if arm==0:a=a*t2
        I.append((np.abs(a)**2).mean(0))
    vs=[vis(i) for i in I]; return vis(np.mean(I,0)),np.std(vs)/np.sqrt(len(vs))
if __name__=='__main__':
    t=time.time(); s0,s1=grat(M,v); print("analytic V0 =%.4f"%(2*s1/s0)); v0=dm(0); print("density matrix V0=%.4f"%v0,"t",time.time()-t)
    av=1-.75*Rb/xi
    for kT in (.26,1.0):
        r=dm(kT)/v0; print("kT",kT,"density-matrix contrast ratio %.4f analytic %.4f"%(r,np.exp(-kT*av)),time.time()-t)
    print("point-nucleus-like kT=.26 analytic",np.exp(-.26))
