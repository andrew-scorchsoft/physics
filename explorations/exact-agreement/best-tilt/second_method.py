"""Test 2 (independent method). No diagonalisation: every evolution is integrated with RK4 on the hopping matrix,
and advances come from numerical derivatives of U(T).
(i) the cut family again; (ii) a different family: every bond switched off smoothly when its own site clock is reached, no blocks."""
import numpy as np
def apply(b,U):                     # H U for hopping strengths b on bonds (x,x+1)
    R=np.zeros_like(U); R[:-1]+=b[:,None]*U[1:]; R[1:]+=b[:,None]*U[:-1]; return R
def rk(bf,t0,t1,U,dt=0.04):
    n=max(1,int(np.ceil(abs(t1-t0)/dt))); h=(t1-t0)/n
    f=lambda t,U:-1j*apply(bf(t),U)
    for i in range(n):
        t=t0+i*h;k1=f(t,U);k2=f(t+h/2,U+h/2*k1);k3=f(t+h/2,U+h/2*k2);k4=f(t+h,U+h*k3);U=U+h/6*(k1+2*k2+2*k3+k4)
    return U
def Ucut(T,L,N):
    one=np.ones(N-1); U=rk(lambda t:one,0,T[0],np.eye(N,dtype=complex))
    for j in range(1,len(T)):
        b=np.ones(N-1); b[:j*L]=0; U=rk(lambda t:b,0,T[j]-T[j-1],U)
    return U
from scipy.special import erf as E
def Usmooth(T,N,sig=0.4):
    Tb=T[:-1]; t0=T.min()-6*sig; t1=T.max()+6*sig; one=np.ones(N-1)
    U=rk(lambda t:one,0,t0,np.eye(N,dtype=complex))
    return rk(lambda t:0.5*(1+E((Tb-t)/sig)),t0,t1,U)
def adv(Uf,T,j,eps=2e-3):
    P=T.copy();P[j]+=eps;M=T.copy();M[j]-=eps; dU=(Uf(P)-Uf(M))/(2*eps); return 1j*dU@Uf(T).conj().T
if __name__=="__main__":
    import sys
    part=sys.argv[1]; N=192 if part=='cut' else 144
    if part=="cut":
        L=16; print("(i) cut family, L=16, ramp, block 1 advance: tail at 64 and 128 sites past the cut, and largest entry left of block")
        for x in (0.7,0.8,0.9,1.1):
            T=np.arange(N//L)*x/2*L; h=adv(lambda T:Ucut(T,L,N),T,1); c=2*L
            print(f"   v*tilt={x}: {np.linalg.norm(h[c+64:],2):.1e} {np.linalg.norm(h[c+128:],2):.1e}   left {np.abs(h[:L]).max():.0e}   anti-Hermitian part {np.abs(h-h.conj().T).max():.0e}")
        T=np.full(N//L,7.3); w,v=np.linalg.eigh(np.eye(N,k=1)+np.eye(N,k=-1)); print("   equal clocks: |U - exp(-iHt)| =",np.abs(Ucut(T,L,N)-(v*np.exp(-7.3j*w))@v.T).max())
    else:
        print("(ii) smoothly switched family, one clock per site, rising ramp; tail 32,64,96 sites ahead and behind")
        for x in (0.7,0.9,1.1):
            T=np.arange(N)*x/2; j=36; h=adv(lambda T:Usmooth(T,N),T,j)
            print(f"   v*tilt={x}: ahead "+" ".join(f"{np.linalg.norm(h[j+d:],2):.1e}" for d in (32,64,96))+f"   behind (32 sites) {np.linalg.norm(h[:j-32],2):.1e}",flush=True)
