"""Referee: what if there is no line at w = m Omega (a step of zero area)? And is the blurring toy an edge effect?
Part A solves F=V+2b... in the time domain: V = Y*F, F=b+o, V=b-o, with Y = d(t)+2 sum d(t-kT) - lam*(2/T)*1(t>0).
(The n = 0 line contributes a constant 2/T to the comb kernel, since sum_n exp(-inDt)*(2/T) = 2 sum d(t-kT).)
Part B repeats the random-coupling toy with more levels, so the drive never reaches the ends."""
import numpy as np
T=1.; N=2000; dt=T/N; P=4*N
def reflect(b,lam):
    # Y*F: half delta at 0 -> F(t); echoes 2F(t-kT); minus lam*(2/T) int_0^t F.  V=2b-F
    F=np.zeros(P,complex); I=0; E=np.zeros(P,complex)  # E(t)=sum_k F(t-kT)
    a=lam*2/T
    for i in range(P):
        E[i]=(E[i-N]+F[i-N]) if i>=N else 0
        # 2b-F = F + 2E - a(I + F dt/2)
        F[i]=(2*b[i]-2*E[i]+a*I)/(2-a*dt/2); I+=F[i]*dt
    return F-b
t=np.arange(P)*dt
for name,al in ((("8pi",25.13),("20.7",20.7),("4ln2",2.773)) if __name__=="__main__" else ()):
    x=.6451*25.1327/al; ms=248.3/al; w=2*np.pi*x/T   # carrier in units of spacing
    tau=4.057/ms*T; up=.3*tau if .3*tau>5*dt else 5*dt
    b=np.exp(-1j*w*t)*np.exp(-t/tau)*(1-np.exp(-t/up))
    for lam in (0,1):
        o=reflect(b,lam); e=lambda s:np.sqrt((abs(o[s])**2).sum()/(abs(b)**2).sum())
        print(f"A alpha={name} zero line {'absent' if lam else 'present'}: returned amplitude (rms) before T {e(slice(0,N)):.3f}, T to 2T {e(slice(N,2*N)):.3f}, after {e(slice(2*N,P)):.3f}")
def ladder(L,d,seed,rnd=True):
    r=np.random.default_rng(seed); M=np.zeros((L*d,L*d))
    for k in range(L):
        for h,w in ((1,1.),(2,.7),(3,.5)):
            if k+h<L:
                B=w*r.standard_normal((d,d))/np.sqrt(d) if rnd else w*np.eye(d)
                M[(k+h)*d:(k+h+1)*d,k*d:(k+1)*d]=B; M[k*d:(k+1)*d,(k+h)*d:(k+h+1)*d]=B.T
    return np.repeat(np.arange(L),d).astype(float),M
def run(E,O,psi,F,steps=160):
    dt=2*np.pi/steps; h=np.exp(-.5j*E*dt); l,V=np.linalg.eigh(O); phi=O@psi; c=[]; p0=(abs(psi)**2*E).sum(); mx=0
    k=lambda v,x:V@(np.exp(-1j*x*l)*(V.T@v))
    for i in range(steps+20):
        c.append(-2*np.vdot(psi,O@phi).imag)
        if i==steps: q=np.sqrt((abs(psi)**2*(E-p0)**2).sum()); 
        x=F*np.cos((i+.5)*dt)*dt; psi=h*k(h*psi,x); phi=h*k(h*phi,x)
    return np.array(c),q
for L,d in (((25,24),(25,1)) if __name__=="__main__" else ()):
    acc={}
    for s in range(3):
        E,O=ladder(L,d,s); r=np.random.default_rng(99+s); psi=np.zeros(L*d,complex); v=r.standard_normal(d)+1j*r.standard_normal(d); psi[L//2*d:(L//2+1)*d]=v/np.linalg.norm(v)
        c0,_=run(E,O,psi,0.); i0=np.argmax(abs(c0[:20]))
        for F in (0,.1,.2,.5,1.):
            c,q=run(E,O,psi,F); acc.setdefault(F,[]).append((q,c[i0]/c0[i0],c[i0+160]/c0[i0]))
    for F in acc: print("B levels",L,"hidden",d,"drive",F,"rms moved, early, at T:",np.round(np.mean(acc[F],0),3),"spread at T",np.round(np.std([a[2] for a in acc[F]]),3))
