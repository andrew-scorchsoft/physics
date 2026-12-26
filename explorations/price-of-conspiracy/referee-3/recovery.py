"""Theorem I: test every step on random mixed states, POVMs, rank-deficient marginals, product mu.
Checks: Alice marginal, trace of tau_c, cost(x,y) <= chi_x - I_{x,y0}, final cap. Own code (referee 3)."""
import numpy as np, sys
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
def gin(a,b): return rng.normal(size=(a,b))+1j*rng.normal(size=(a,b))
def fpow(H,z,tol=1e-12):
    w,V=np.linalg.eigh(H); f=np.array([ (x+0j)**z if x>tol else 0 for x in w]); return (V*f)@V.conj().T
def povm(d,m,rank):
    Ms=[]
    for _ in range(m):
        g=gin(d,rank); Ms.append(g@g.conj().T)
    S=fpow(sum(Ms),-.5); return [S@M@S for M in Ms]
def ent(r):
    w=np.linalg.eigvalsh(r); w=w[w>1e-14]; return -(w*np.log2(w)).sum()
def D(p,q):
    k=p>1e-14
    if (q[k]<1e-16).any(): return np.inf
    return (p[k]*np.log2(p[k]/q[k])).sum()
# beta_0(t)=pi/2 /(cosh(pi t)+1)
ts=np.linspace(-12,12,1201); b0=np.pi/2/(np.cosh(np.pi*ts)+1); b0/=b0.sum()
worst=-9; capworst=0; err=0
for trial in range(250):
    dA,dB=rng.integers(2,5,2); r=rng.integers(1,dA*dB+1) if trial%3 else 1
    g=gin(dA*dB,r)*np.exp(rng.normal(size=(1,r))*2); rho=g@g.conj().T
    if trial%4==0 and dB>2: # rank-deficient B
        P=np.diag([1]*(dB-1)+[0]); U=np.linalg.qr(gin(dB,dB))[0]; K=np.kron(np.eye(dA),U@P); rho=K@rho@K.conj().T
    rho/=np.trace(rho).real; R4=rho.reshape(dA,dB,dA,dB); rB=np.einsum('iaib->ab',R4)
    nx,ny=3,3; mu=np.outer(rng.dirichlet([1]*nx),rng.dirichlet([1]*ny))
    def meas(d):
        return povm(d,max(d,rng.integers(2,6)),rng.integers(1,d+1))
    A=[meas(dA) for _ in range(nx)]; B=[meas(dB) for _ in range(ny)]
    if trial%4==0 and dB>2: # some outcome of zero probability
        Q=U[:,-1:]@U[:,-1:].conj().T; B[0]=[Q,np.eye(dB)-Q]
    chi=np.zeros(nx); I=np.zeros((nx,ny)); sig=[[np.einsum('ji,iajb->ab',M,R4) for M in X] for X in A]
    pj=[[np.array([[np.trace(s@N).real for N in Y] for s in sig[x]]).clip(0) for Y in B] for x in range(nx)]
    for x in range(nx):
        chi[x]=ent(rB)-sum(np.trace(s).real*ent(s/np.trace(s).real) for s in sig[x] if np.trace(s).real>1e-13)
        for y in range(ny): I[x,y]=D(pj[x][y].ravel(),np.outer(pj[x][y].sum(1),pj[x][y].sum(0)).ravel())
    pw=[fpow(rB,(1+1j*t)/2) for t in ts]
    costs=[(mu*I).sum()]
    for y0 in range(ny):
        tau=[];pc=[]
        for M in B[y0]:
            q=np.trace(rB@M).real; pc.append(q)
            T=sum(b*(P@M@P.conj().T) for b,P in zip(b0,pw)) if q>1e-13 else None
            if T is not None: T=T/q; err=max(err,abs(np.trace(T)-1))
            tau.append(T)
        tot=0
        for x in range(nx):
            for y in range(ny):
                mod=np.zeros_like(pj[x][y])
                for c,T in enumerate(tau):
                    if T is None: continue
                    mod+=np.outer(pj[x][y0][:,c], [np.trace(T@N).real for N in B[y]])
                err=max(err,abs(mod.sum(1)-pj[x][y].sum(1)).max())
                c_=D(pj[x][y].ravel(),mod.clip(0).ravel()); worst=max(worst,c_-(chi[x]-I[x,y0])); tot+=mu[x,y]*c_
        costs.append(tot)
    capworst=max(capworst,min(costs)/(.5*(mu.sum(1)@chi)))
print("max of cost - (chi-I) (must be <=0):",worst); print("max min-cost/(chi/2) (<=1):",capworst); print("max trace/marginal error:",err)
