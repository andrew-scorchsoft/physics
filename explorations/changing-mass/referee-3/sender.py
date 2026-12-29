"""Mirror rule: the sender's label in the kernel. For one switch K = k_a - (D/rho) sum_{z after} k_b(z,x) k_a(y,z).
Average, blurred, mode by mode, next to the frozen (receiver's label) rule. Also the single-point 'one inserted point' noise of each."""
from modes import *
from mecke import V3
h=.05; m=2**.5
def both(T, ts, rho, nq=200, qmax=7.):
    t=np.arange(round((T+2)/h)+1)*h-1; tau=np.arange(2*(len(t)-1)+1)*h/2; x,wq=np.polynomial.legendre.leggauss(nq); q=(x+1)/2*qmax; wq=wq/2*qmax
    lag=t+1; R=np.sqrt(np.maximum(lag[:,None]**2-tau[None]**2,0)); ins=(tau[None]<=lag[:,None]+1e-9)*(h/2); (Ka,ka0),(Kb,kb0)=kprime(tau,1.,rho),kprime(tau,2.,rho)
    w=wt(t); n=len(t); aft=np.where(np.abs(t-ts)<1e-6,.5,(t>ts)*1.); F=np.empty((nq,n)); S=np.empty((nq,n)); c=lambda k,g: h*np.convolve(k,g)[:n]
    for i,Q in enumerate(q):
        H=lambda r:2*(np.sin(Q*r)-Q*r*np.cos(Q*r))/Q**2; HR=H(R)*ins; ka=2*np.pi/Q*(H(lag)*ka0+HR@Ka); kb=2*np.pi/Q*(H(lag)*kb0+HR@Kb)
        pa=c(ka,w); F[i]=np.where(t<=ts+1e-6,pa,c(kb,w)+c(kb,pa*(1-aft))); S[i]=pa-c(kb,pa*aft)
    W=wq*q*q/(2*np.pi**2)*blobs()(q)**2; nw=round(1/h); wd=wt(np.arange(-nw,nw+1)*h)*h; return [np.convolve(W@A,wd,'valid') for A in (F,S)]
if __name__ == "__main__":
  for ts,Tm in ((10,20),(6,40)):
      G=solve(Switch(ts),Tm,1.,h=h,nq=200)[2]
      for rho in (1,4,16):
          F,S=both(Tm,ts,rho); t=np.arange(len(F))*h
          for nm,D in (('receiver label',F),('sender label  ',S)):
              print(f"switch@{ts} rho={rho:2d} {nm} avg error/signal: "+' '.join(f"{x}:{amp(D-G,h,m,i)/amp(G,h,m,i):.3f}" for x in ((12,14,16,18,20) if ts==10 else (9,12,16,20,30,40)) for i in [np.argmin(abs(t-x))]),flush=True)
  def V3after(T,ts,rho): return V3(T,T,rho)-V3(T,ts,rho)
  print("single points, inserted-point noise over free-wave size, switch at 6 (receiver label, sender label)")
  for T in (9,12,20,40,80):
      y=2**.25/(4*np.pi)*np.sqrt(2/np.pi)*T**-1.5; print(T,[f"rho={r}: {np.sqrt(V3(T,6,r))/y:.2f}, {np.sqrt(V3after(T,6,r))/y:.2f}" for r in (1,16,256)])
