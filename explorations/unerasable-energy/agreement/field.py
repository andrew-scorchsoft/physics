"""Scalar field with phi^4 term on a slice t=T(x) of flat 1+1 spacetime; the clock record T_i is part of the state.
Advance at i: T_i -> T_i+N_i, fields move by h_i = (pi-T'phi')^2/(2(1-T'^2)) + phi'^2/2 + V(phi). Exact continuum answer: order never matters.
Lattice: derivatives with stencil half-width r. Method A: commutator of the vector fields (complex step). Method B: finite advances (RK4)."""
import numpy as np, sys
C={1:[.5],2:[2/3,-1/12],3:[3/4,-3/20,1/60]}
m2,g=1.,2.
def d(f,a,r): return sum(c*(np.roll(f,-k-1)-np.roll(f,k+1)) for k,c in enumerate(C[r]))/a
def X(z,N,a,r):
    T,p,q=z; Tp,fp=d(T,a,r),d(p,a,r); v=(q-Tp*fp)/(1-Tp**2)
    # h = v(pi-T'p') /2 + p'^2/2 + V ; dh/dpi=v ; dh/dphi' = -T'v + p'
    return np.array([N+0*T, N*v, d(N*(fp-Tp*v),a,r)-N*(m2*p+g*p**3)])
def comm(z,N,M,a,r):
    e=1e-30; J=lambda W,V:X(z+1j*e*V,W,a,r).imag/e
    return J(M,X(z,N,a,r))-J(N,X(z,M,a,r))
def go(z,N,a,r):
    n=int(np.ceil(4*np.abs(N).max()/a))+4; h=1/n
    for _ in range(n):
        k1=X(z,N,a,r);k2=X(z+h/2*k1,N,a,r);k3=X(z+h/2*k2,N,a,r);k4=X(z+h*k3,N,a,r); z=z+h/6*(k1+2*k2+2*k3+k4)
    return z
def setup(L):
    x=2*np.pi*np.arange(L)/L
    b=lambda c:np.exp(2*(np.cos(x-c)-1))
    return x,x[1],np.array([.2*np.sin(x),.5*np.cos(x)+.2*np.sin(2*x),.3*np.sin(x)]),b(2.6),b(3.6)
if __name__=="__main__":
    print("smooth state: rms disagreement in (phi,pi).  A=commutator, B=finite advances (size 0.3) in the two orders")
    for r in (1,2,3):
        old=None
        for L in (32,64,128,256):
            x,a,z,N,M=setup(L)
            A=np.sqrt((comm(z,N,M,a,r)[1:]**2).mean())
            D=go(go(z,.3*N,a,r),.3*M,a,r)-go(go(z,.3*M,a,r),.3*N,a,r)
            assert abs(D[0]).max()<1e-12
            B=np.sqrt((D[1:]**2).mean())
            print("r=%d L=%3d A=%.3e B=%.3e"%(r,L,A,B),"" if old is None else " orders A %.2f B %.2f"%(np.log2(old[0]/A),np.log2(old[1]/B))); old=(A,B)
    print("cutoff-scale state: phi random site to site, amplitude 0.1, pi=phi-size/a; small-step disagreement, commutator relative to a^-2")
    rng=np.random.default_rng(3)
    for r in (1,2,3):
        out=[]
        for L in (32,64,128,256):
            x,a,z,N,M=setup(L); z=np.array([0*x,.1*rng.normal(size=L),.1*rng.normal(size=L)/a]); 
            N=(np.arange(L)%2==0)*1.;M=1-N
            c=comm(z,N,M,a,r); out.append(np.sqrt((c[1]**2).mean())/np.sqrt((z[1]**2).mean())*a**2)
        print("r=%d a^2*|[X_N,X_M]phi|/|phi| at L=32..256:"%r,np.round(out,3))
