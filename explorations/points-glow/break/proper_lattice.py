"""A lattice with ordinary local dynamics (leapfrog, time step tau, spacing b, tau b^3=1), and the same cut-off field with vertices at RANDOM points.
Chance / (sum h^2) against the contact value w^n. phi^n lowest order, whole periodic box, window cos^2 in time."""
import numpy as np
m=0.3
def W_leap(c,L,Nt):
    b=c**-.25;tau=c*b;k=2*np.pi*np.fft.fftfreq(L,b);s=np.sin(k*b/2)**2
    S=(tau/b)**2*(s[:,None,None]+s[None,:,None]+s[None,None,:])+(m*tau/2)**2
    assert S.max()<1;om=2*np.arcsin(np.sqrt(S))/tau;amp=1/(2*np.sin(om*tau)/tau*b**3)
    t=np.arange(-Nt,Nt+1)*tau
    return t,tau,b,om.max(),[np.fft.ifftn(amp*np.exp(-1j*om*x)) for x in t]
L=16
for c in(0.40,0.55):
    Nt=192;t,tau,b,omx,W=W_leap(c,L,Nt);w=W[Nt][0,0,0].real
    F={n:np.array([(x**n).sum() for x in W]) for n in(2,3,4)}
    print(f"leapfrog tau/b={c} tau={tau:.3f} b={b:.3f} w={w:.4f}  omega_max*tau/2pi={omx*tau/2/np.pi:.3f} (phi^n dark if < 1/n)")
    for K in(12,24,48,96,192):
        h=np.cos(np.pi*(np.arange(K)+.5-K/2)/K)**2;ac=np.correlate(h,h,'full')
        r=[]
        for n in(2,3,4):r.append((ac*F[n][Nt-K+1:Nt+K]).sum().real/(h@h)/w**n)
        print(f"   duration {K*tau:6.1f}: total/contact n2 {r[0]:.3e} n3 {r[1]:.3e} n4 {r[2]:.3e}",flush=True)
print('random vertices, cut-off continuum field |k|<pi, m=0.3, box 6^3')
Lb=6.;q=np.arange(-4,5)*2*np.pi/Lb;K=np.stack(np.meshgrid(q,q,q,indexing='ij'),-1).reshape(-1,3);K=K[np.linalg.norm(K,axis=1)<np.pi];om=np.sqrt((K**2).sum(1)+m*m);amp=1/(2*om*Lb**3);w=amp.sum()
for T in(4,8,16,32):
    acc=[]
    for r in range(6):
        rng=np.random.default_rng(T*10+r);N=rng.poisson(Lb**3*T);x=rng.uniform(0,Lb,(N,3));tt=rng.uniform(-T/2,T/2,N)
        u=np.exp(1j*(x@K.T-tt[:,None]*om))*np.sqrt(amp);W=u@u.conj().T;h=np.cos(np.pi*tt/T)**2
        acc.append([(h@(W**n)@h).real/(h@h)/w**n for n in(2,3,4)])
    print(f"   T={T} N~{Lb**3*T:.0f} w={w:.4f} total/contact n2,n3,n4:",np.round(np.mean(acc,0),3),'+-',np.round(np.std(acc,0)/5**.5,3),flush=True)
