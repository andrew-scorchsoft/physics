"""Reading (B). How far can a completely positive generator L' be from L if every
one-species average agrees for every joint input?  Semidefinite programme over ALL
generators (nothing assumed about kicks: any joint, non-linear or unitary part is allowed).
L' is described by the Choi matrix C' of the generator; legal iff Q C' Q >= 0 with Q the
projector off the maximally entangled vector.  The legal set may be a single point (no interior), so
positivity is relaxed to >= -delta and delta is taken to 0: a unique law gives deviation -> 0,
a non-unique one keeps an O(1) deviation."""
import numpy as np, cvxpy as cp, sys
rng=np.random.default_rng(1)
def dag(a): return a.conj().T
def gen(Vs,H):
    n=len(H); K=sum(dag(V)@V for V in Vs)/2+1j*H
    return lambda r: sum(V@r@dag(V) for V in Vs)-K@r-r@dag(K)
def choi(L,n):
    C=np.zeros((n*n,n*n),complex)
    for i in range(n):
        for j in range(n):
            E=np.zeros((n,n),complex);E[i,j]=1
            C+=np.kron(E,L(E))
    return C
def basis(d):
    B=[]
    for i in range(d):
        for j in range(i+1,d):
            m=np.zeros((d,d),complex);m[i,j]=m[j,i]=1;B.append(m/np.sqrt(2))
            m=np.zeros((d,d),complex);m[i,j]=-1j;m[j,i]=1j;B.append(m/np.sqrt(2))
    for k in range(1,d):
        m=np.diag([1.]*k+[-k]+[0.]*(d-k-1)).astype(complex);B.append(m/np.linalg.norm(m))
    return B
def run(Vs,d1,d2,ntry=4,delta=1e-5):
    # every D with both marginals zero is D(rho)=sum_ab s_a x s_b Tr(G_ab rho), s_a,s_b traceless,
    # G_ab any Hermitian matrix: that solves the "same averages" conditions exactly.
    n=d1*d2; C0=choi(gen(Vs,np.zeros((n,n),complex)),n)
    om=np.eye(n).reshape(-1)/np.sqrt(n); Q=np.linalg.svd(np.eye(n*n)-np.outer(om,om))[0][:,:n*n-1]
    HB=basis(n)+[np.eye(n)/np.sqrt(n)]
    full=np.array([np.kron(h.T,np.kron(x,y)) for x in basis(d1) for y in basis(d2) for h in HB])
    red=np.array([dag(Q)@f@Q for f in full]); m=n*n-1
    c=cp.Variable(len(full))
    # real form of a Hermitian matrix inequality
    big=lambda M: np.block([[M.real,-M.imag],[M.imag,M.real]])
    R=np.array([big(r).reshape(-1) for r in red]); B0=big(dag(Q)@C0@Q)+delta*np.eye(2*m)
    X=cp.reshape(R.T@c,(2*m,2*m),order='C')+B0
    obj=cp.Parameter(len(full)); pr=cp.Problem(cp.Maximize(obj@c),[(X+X.T)/2>>0]); best=0
    for t in range(ntry):
        v=rng.normal(size=len(full)); obj.value=v/np.linalg.norm(v)
        try: pr.solve(solver=cp.CLARABEL)
        except Exception: pr.solve(solver=cp.SCS,eps=1e-7,max_iters=200000)
        if c.value is not None: best=max(best,np.linalg.norm(c.value))
    return best,np.linalg.norm(C0),pr.status
if __name__=="__main__":
    sm=np.array([[0,1],[0,0]],complex); sp=sm.T; sx=sm+sp; I=np.eye(2)
    def lin(As,Bs,m,d1=2,d2=2):
        # A coupled to env vector e1, B to m*e1+sqrt(1-|m|^2)e2
        out=[]
        for A,B in zip(As,Bs):
            A=np.kron(A,np.eye(d2));B=np.kron(np.eye(d1),B)
            out+= [A+np.conj(m)*B, np.sqrt(1-abs(m)**2)*B]
        return out
    show=lambda name,V,d1=2,d2=2,nt=4: print("%-58s"%name,"|L|=%.2f  max|L'-L|:"%run(V,d1,d2,1,1e-3)[1],"  ".join("d=%g: %.4f"%(de,run(V,d1,d2,nt,de)[0]) for de in (1e-2,1e-4,1e-6)),flush=True)
    for m in (0,0.5,1.0): show("both dark (lowering), overlap %.1f"%m,lin([sm],[sm],m))
    show("only species 2 dark; 1 gets unitary kicks",[np.kron(sx,I),np.kron(I,sm)])
    show("neither dark; both get unitary kicks",[np.kron(sx,I),np.kron(I,sx)])
    for nb in (1e-3,1e-2,1e-1,1): show("thermal vacuum-glow n=%g, full overlap"%nb,lin([np.sqrt(1+nb)*sm,np.sqrt(nb)*sp],[np.sqrt(1+nb)*sm,np.sqrt(nb)*sp],1.0))
    a=np.array([[0,1,.4],[0,0,1.3],[0,0,0]],complex)
    show("qutrit x qubit, both dark, overlap 0.6",lin([a],[sm],.6,3,2),3,2,1)
