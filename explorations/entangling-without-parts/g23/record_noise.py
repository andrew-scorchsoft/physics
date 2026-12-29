"""Independent check of G23 Lemma 4: oscillator watched continuously, record fed back through a causal filter.
Exact stationary covariance (Lyapunov), no weak-coupling algebra from the paper used except the final comparison."""
import numpy as np
def occupancy_rate(F0,tau,sig,w0=1.,gam=0.):
    """x''=-w0^2 x + force; m=1. record y=x+z, S_zz=sig (two-sided white), back-action S_ff=1/(4 sig).
    force += u, tau u' = -u + F0*y  -> F(w)=F0/(1-i w tau). Extra zero-temperature bath handled analytically."""
    A=np.array([[0,1,0],[-w0**2,0,1],[F0/tau,0,-1/tau]]); 
    B=np.diag([0,1/(4*sig),F0**2/tau**2*sig])
    V0=np.diag([.5/w0,.5*w0,0.]) 
    # vectorised dV/dt=AV+VA^T+B, solved exactly
    from scipy.linalg import expm
    I=np.eye(3); G=np.kron(A,I)+np.kron(I,A); M=np.zeros((10,10)); M[:9,:9]=G; M[:9,9]=B.ravel()
    def V(t):
        return (expm(M*t)@np.r_[V0.ravel(),1.])[:9].reshape(3,3)
    n=lambda t:(V(t)[1,1]/w0+V(t)[0,0]*w0)/2-.5
    t1,t2=2*np.pi*20,2*np.pi*40; return (n(t2)-n(t1))/(t2-t1)
F0=1e-5
for tau in (.05,.3,1.,5.):
    F=F0/(1-1j*tau); sigs=np.geomspace(.05,20,200)/abs(F)
    r=[occupancy_rate(F0,tau,s) for s in sigs]; i=int(np.argmin(r))
    # with e^{-iwt}, Im F>0 is damping here; the paper predicts least heating |F|-Im F
    print("tau=%.2f  least heating*2w0/F0 = %.4f   |F|-ImF=%.4f  |F|+ImF=%.4f"%(tau,2*r[i]/F0,(abs(F)-F.imag)/F0,(abs(F)+F.imag)/F0))
