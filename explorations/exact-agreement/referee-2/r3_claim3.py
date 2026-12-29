"""Claim 3: exact commutation, analytic structure, tail bound with tilt, delta=0 and large sigma."""
import numpy as np, sys
from math import erf,exp,e,pi,sqrt,lgamma,log
rng=np.random.default_rng(3)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]).astype(complex);I=np.eye(2)
def loc(op,x,N,s=2): return np.kron(np.kron(np.eye(2**x),op),np.eye(2**(N-x-s)))
def randh():
    A=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));A=A+A.conj().T;return A/np.linalg.norm(A,2)
def hhat(x,T,h,N,sig,M=900,terms=None):
    terms=range(len(h)) if terms is None else terms
    lo,hi=T[x]-6.*sig,max([T[y] for y in terms]+[T[x]])+6.5*sig; dt=(hi-lo)/M
    V=np.eye(2**N,dtype=complex);out=np.zeros_like(V)
    for i in range(M-1,-1,-1):
        t=lo+(i+.5)*dt; G=sum(.5*(1+erf((T[y]-t)/sig))*h[y] for y in terms)
        l,W=np.linalg.eigh(G); half=(W*np.exp(-.5j*dt*l))@W.conj().T; V=V@half
        g=exp(-((T[x]-t)/sig)**2)/(sig*sqrt(pi)); 
        if g>1e-20: out+=dt*g*(V@h[x]@V.conj().T)
        V=V@half
    return out
nrm=lambda A:np.linalg.norm(A,2)
if __name__=="__main__":
    N=5;h=[loc(randh(),x,N) for x in range(N-1)]
    for tilt in (.05,.5,3.):
        T=np.array([0,tilt,-.3*tilt,.6*tilt]);sig=.4;ep=1e-3
        r=[];cs=[]
        for x,y in ((0,1),(1,2),(0,3)):
            def d(a,b): 
                Tp=T.copy();Tp[b]+=ep;Tm=T.copy();Tm[b]-=ep; return (hhat(a,Tp,h,N,sig)-hhat(a,Tm,h,N,sig))/(2*ep)
            A,B=hhat(x,T,h,N,sig),hhat(y,T,h,N,sig)
            r.append(nrm(-1j*d(y,x)+1j*d(x,y)+A@B-B@A)); cs.append(nrm(A@B-B@A))
        print(f"curvature norms tilt {tilt}: {np.array(r)}   vs commutator term alone {np.round(cs,3)}")
    T=np.full(4,.7);print("sum hhat - H at equal clocks:",nrm(sum(hhat(x,T,h,N,.4) for x in range(4))-sum(h)))
    N=7;h=[loc(randh(),x,N) for x in range(N-1)];dst=1/(4*e)
    print(f"delta* = 1/(2 e kappa J) = {dst:.4f} (kappa=2). columns: tail at n=1..5; bound J e^(s^2/2d^2) sum_m>=n (2 kappa J d)^m m^m/m!")
    def bound(n,d,s): 
        return exp(s*s/2/d/d)*sum(exp(m*log(4*d)+m*log(m)-lgamma(m+1)) for m in range(n,400)) if d<dst else float('inf')
    for sig in (.02,.3):
        for d in (0,.25*dst,.5*dst,.9*dst,2*dst,5*dst,10*dst):
            T=np.arange(N-1)*d; full=hhat(0,T,h,N,sig,300)
            t=[nrm(full-hhat(0,T,h,N,sig,300,range(n))) for n in range(1,6)]
            b=[min([bound(n,D,sig) for D in np.linspace(max(d,sig/30,.01*dst),.999*dst,60)]) if d<dst else np.inf for n in range(1,6)]
            print(f"sig={sig} d/d*={d/dst:5.2f} tail",' '.join(f'{v:.1e}' for v in t),'| bound',' '.join(f'{v:.1e}' for v in b),'| ok',all(x<=1.001*y+1e-6 for x,y in zip(t,b)))
