"""Method B (free fermions, one-particle matrices, large chain). Exact, analytic, quasi-local constraints for an ordinary
hopping Hamiltonian H = sum_x h_x.  U(T)=Texp(-i int sum_x s(T_x-tau) h_x), s=(1+erf)/2.  K_x = p_x + hhat_x, hhat_x = i (d_x U) U^+.
hhat_x computed from the integral formula, flatness then tested by finite differences of hhat."""
import numpy as np
from scipy.special import erf
def h(x,n,J=1.):
    m=np.zeros((n,n),complex); m[x,x+1]=m[x+1,x]=J; return m
def expm_h(M):
    e,v=np.linalg.eigh(M); return (v*np.exp(-1j*e))@v.conj().T
s=lambda u,sg:.5*(1+erf(u/sg)); ds=lambda u,sg:np.exp(-(u/sg)**2)/(sg*np.sqrt(np.pi))
def run(T,sg,dt,xs,n):
    lo,hi=T.min()-5*sg,T.max()+5*sg; m=int(np.ceil((hi-lo)/dt)); dt=(hi-lo)/m
    V=np.eye(n,dtype=complex); out={x:np.zeros((n,n),complex) for x in xs}
    H=[h(x,n) for x in range(n-1)]
    for k in reversed(range(m)):          # V(infinity,tau), built from the top down
        c=lo+(k+.5)*dt; M=np.zeros((n,n),complex); sv=s(T-c,sg)
        i=np.arange(n-1); M[i,i+1]=M[i+1,i]=sv
        half=expm_h(M*dt/2); Vm=V@half
        for x in xs: out[x]+=dt*ds(T[x]-c,sg)*(Vm@H[x]@Vm.conj().T)
        V=Vm@half
    e0=expm_h(sum(H)*lo)                  # reference: undo free evolution from lo to 0
    return out,V@e0
if __name__=="__main__":
    rng=np.random.default_rng(0); sg=.3; n=10; T=np.cumsum(rng.uniform(-.2,.2,n-1)); xs=[4,5]
    for dt in (.04,.02):
        o,U=run(T,sg,dt,xs,n); e=1e-4; d={}
        for a,b in((4,5),(5,4)):
            Tp=T.copy();Tp[a]+=e;Tm=T.copy();Tm[a]-=e
            d[a,b]=(run(Tp,sg,dt,[b],n)[0][b]-run(Tm,sg,dt,[b],n)[0][b])/(2*e)
        F=d[4,5]-d[5,4]+1j*(o[4]@o[5]-o[5]@o[4])
        print(f"dt={dt}: curvature of the clocks 4,5: {abs(F).max():.2e}  (size of commutator alone {abs(o[4]@o[5]-o[5]@o[4]).max():.2e})")
    H=sum(h(x,n) for x in range(n-1)); _,U=run(np.full(n-1,2.),sg,.02,[],n)
    print("flat clocks T=2: |U - exp(-2iH)| =",abs(U-expm_h(2*H)).max())
    n=92; x0=10; ds_=np.arange(n-1)-x0
    print("tail: largest element of hhat_x touching site x+1+d, clocks tilted by delta per site (worst case, uphill)")
    print(" delta*v (v=2):  "+"".join(f"d={d:<8}" for d in (2,5,10,20,40,60)))
    for delta in (0.,.1,.2,.3,.4,.6,.8):
        T=delta*np.abs(ds_); o,_=run(T,.3,.04,[x0],n)
        print(f"   {2*delta:4.1f}         "+"".join(f"{abs(o[x0][x0+1+d]).max():<10.1e}" for d in (2,5,10,20,40,60)))
