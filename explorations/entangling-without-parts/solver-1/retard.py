"""Second-method check of the 'no first-order retardation deficit' claim: point charges, finite splittings (Bose geometry),
Fokker action  theta_ab = 1/2 int dt sum_{ret,adv} (1 - v_a v_b)/(R -+ n.v_b) , c=1; entangling part = mixed difference
over the four branch pairs, divided by the instantaneous Coulomb value for the same motion.  Naive guess: 1-d/T."""
import numpy as np
def path(x0,amp,T,tau):
    def f(t):
        u=np.clip(np.minimum(t,T-t)/tau,0,1); s=np.sign(T/2-t)
        return x0+amp*(10*u**3-15*u**4+6*u**5), amp*s/tau*np.where((u>0)&(u<1),30*u**2*(1-u)**2,0)
    return f
def run(T,tau,L=1.,s=.4,n=400001):
    t=np.linspace(-3,T+3,n); dt=t[1]-t[0]; out=[0.,0.]
    for sa in(1,-1):
        for sb in(1,-1):
            A,B=path(0,sa*s/2,T,tau),path(L,sb*s/2,T,tau)
            xa,va=A(t); xb0,_=B(t); tot=0
            for sg in(-1,1):
                tr=t+sg*(xb0-xa)
                for _ in range(60): tr=t+sg*(B(tr)[0]-xa)
                xb,vb=B(tr); R=xb-xa            # dR condition: t_r = t -+ R
                tot=tot+.5*(1-va*vb)/(R*(1-sg*vb))   # Jacobian |1 -+ n.v_b|
            out[0]+=sa*sb*tot.sum()*dt; out[1]+=sa*sb*(1/(xb0-xa)).sum()*dt
    return out[0]/out[1]
print("T/d(centres)  tau   theta/theta_instant -1   naive -d/T   (d/T)(d/tau) scale")
for T,tau in((5,2),(10,4),(20,8),(40,16),(20,2),(40,2),(80,2)): print(f"{T:6.0f} {tau:6.0f}  {run(T,tau)-1:+.3e}   {-1/T:+.3e}   {1/(T*tau):.1e}")
