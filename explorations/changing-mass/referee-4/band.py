"""Closed form check: forced noise = mean of |wave|^2 when m^2 -> m^2(1+zeta), zeta CIRCULAR COMPLEX Gaussian
with covariance (projector on allowed psi)/rho.  Growth rate of the norm from a k=0 start when zeta only has
|q0|,|q1|<=Lam.  Prediction for Lam<<m: rate = lam*Lam/(4 pi m^2).  All wavelengths: lam/(4m)."""
import numpy as np
rng=np.random.default_rng(5)
def grow(Lam,lam,T,M,dx=.5,dt=.2,Lx=256.):
    N=int(Lx/dx); nt=int(T/dt); k=2*np.pi*np.fft.fftfreq(N,dx); w=np.sqrt(1+k*k)
    pad=int(1.5*nt) if Lam*T>10 else 4*nt
    q0=2*np.pi*np.fft.fftfreq(pad,dt); mask=(abs(q0)[:,None]<=Lam)&(abs(k)[None]<=Lam)
    en=np.zeros((M,nt+1)); c,s=np.cos(w*dt),np.sin(w*dt)
    for r in range(M):
        z=(rng.normal(size=(pad,N))+1j*rng.normal(size=(pad,N)))/np.sqrt(2*dx*dt)*np.sqrt(lam)
        z=np.fft.ifft2(np.fft.fft2(z)*mask)[:nt]
        f=np.ones(N,complex); p=np.fft.ifft(-1j*w*np.fft.fft(f)) # positive-frequency start
        en[r,0]=1
        for i in range(nt):
            p=p-dt*z[i]*f                 # kick, zeta m^2
            F,P=np.fft.fft(f),np.fft.fft(p)
            f=np.fft.ifft(F*c+P*s/w); p=np.fft.ifft(-F*w*s+P*c)
            F,P=np.fft.fft(f),np.fft.fft(p)
            en[r,i+1]=np.sum(abs(F*w)**2/w+abs(P)**2/w)/(2*N*N)
    return np.arange(nt+1)*dt,en
if __name__=="__main__":
    for Lam,lam,T,M in [(.1,2.,150,60),(.2,2.,80,60),(.4,1.,80,60),(.4,2.,40,80)]:
        t,e=grow(Lam,lam,T,M); m=e.mean(0); i0=len(t)//4
        r=np.polyfit(t[i0:],np.log(m[i0:]),1)[0]
        b=[np.polyfit(t[i0:],np.log(e[rng.integers(0,M,M)].mean(0)[i0:]),1)[0] for _ in range(100)]
        print(f"Lam={Lam} lam={lam}: rate {r:.4f}({np.std(b):.4f}) predicted {lam*Lam/(4*np.pi):.4f}  final/initial {m[-1]:.2f}",flush=True)
