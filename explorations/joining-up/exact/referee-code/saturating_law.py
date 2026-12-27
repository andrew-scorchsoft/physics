"""[mine] A law that obeys (i), (ii) and (iii) with a FINITE average rate N/T in one space dimension.
Section 7's example plus loss of species 1 at the relativistic rate: amplitude falls as exp(-kap t/(2E)) (proper-time decay).
Loss into an empty bath acts on species 1 alone, so it can't entangle, and it respects shifts and boosts.
 n_T(k) = c^2/(4E) int ds rho(s)/E_s {|chi(E-E_s)|^2+|chi(E+E_s)|^2},  chi(w) = int_0^T exp((iw-g)t) dt, g = kap/(2E)."""
import numpy as np
pi=np.pi; rho=lambda s:s*np.exp(-s); c=.3
def chi(w,g,T):
    z=1j*w-g; return np.where(np.abs(z*T)<1e-8,T,(np.exp(z*T)-1)/np.where(z==0,1,z))
def n(k,T,kap,window=False):
    E=np.hypot(k,1); g=kap/(2*E); w0=max(2*pi/T,g)
    hi=np.sqrt(k*k+40)-E; lo=k-E
    near=np.linspace(max(lo,-60*w0),min(hi,60*w0),20001); xs=np.unique(np.concatenate([np.linspace(lo,hi,20001),near]))
    x=(xs[1:]+xs[:-1])/2; dx=np.diff(xs); Es=E+x; S=Es*Es-k*k
    if window: f=lambda w: T/2*(np.sinc(w*T/2/pi)+.5*np.sinc(w*T/2/pi-1)+.5*np.sinc(w*T/2/pi+1))
    else: f=lambda w: chi(w,g,T)
    return c*c/(4*E)*np.sum(rho(np.maximum(S,0))*2*dx*(abs(f(x))**2+abs(f(E+Es))**2))
def N(T,kap,d,kmax,window=False,m=160):
    k=np.geomspace(1e-3,kmax,m); y=np.array([n(q,T,kap,window) for q in k]); W=(1/pi if d==1 else k*k/(2*pi**2))*y*k
    return np.sum((W[1:]+W[:-1])/2*np.diff(np.log(k)))
if __name__=="__main__":
    print("one mode: n_T(k), kap = 0.5.  Limit pi c^2 rho/kap ~",round(pi*c*c*rho(1.)/.5,4))
    for k in (1,10): print("  k=%d"%k,[float(round(n(k,T,.5),4)) for T in (10,100,1000,10000)],"  no loss:",[float(round(n(k,T,0),3)) for T in (10,100,1000)])
    print("one space dimension, N/T, all momenta:");
    for T in (30,300,3000,30000): print(f"  T={T:6d}  no loss {N(T,0,1,300*T)/T:.5f}   kap=.5 {N(T,.5,1,300*T)/T:.5f}")
    # response of boosted cells, near the end of the run
    def cell(gam,T,back,kap,p0=.5):
        v=np.sqrt(1-1/gam**2); q=np.linspace(-.5,1.5,161); dq=q[1]-q[0]; Eq=np.hypot(q,1)
        h=np.exp(-(q-p0)**2/.08); h/=np.sqrt(np.sum(h*h*dq/(4*pi*Eq))); k=gam*(q+v*Eq); E=gam*(Eq+v*q)
        ds=.02; ss=np.arange(ds/2,8,ds); P=np.linspace(-1.5,2.5,401); SS,PP=np.meshgrid(ss,P,indexing='ij')
        f=lambda s,p: np.exp(-(s-1)**2/.18-(p-p0)**2/.08); nor=np.sum(rho(SS)*f(SS,PP)**2/(4*pi*np.sqrt(PP**2+SS)))*ds*(P[1]-P[0])
        r=0
        for i in range(len(q)):
            Es=np.sqrt(k[i]**2+ss); w=E[i]-Es; g=kap/(2*E[i]); p=gam*(k[i]-v*Es); tau=T-back
            # int_0^T e^{iw(t-tau)} e^{-g(T-t)} dt
            z=1j*w+g; I=(np.exp(1j*w*back)-np.exp(-z*T+1j*w*back))/z
            r+=dq/(4*pi*Eq[i])*h[i]*np.sum(rho(ss)*f(ss,p)/(2*Es)*I)*ds
        return abs(c*r/np.sqrt(nor))
    print("response of a cell centred a time 6 gamma before the end, kap=.5:   T/gamma = 12, 100")
    for g in (1.0001,3,10,30,100,300): print(f"  gamma={g:6.0f}  {cell(g,12*g,6*g,.5):.4f}  {cell(g,100*g,6*g,.5):.4f}")
    print("and deep inside the run (centred 60 gamma before the end): ",[float(round(cell(g,100*g,60*g,.5),6)) for g in (3,30,300)])
    print("\nThree space dimensions, no loss, SMOOTH switching (a sin^2 window of length T=32): density with |k|<K")
    print("  ",[(K,float(round(N(32,0,3,K,True),2))) for K in (32,320,3200,32000)],"  grows as K: not caused by sharp edges")
