"""Model 1, method A. One plaquette of U(1) (or Z_N) lattice gauge theory, Gauss's law SOLVED.
Vertices TL,BL (lab A, one charge +1 at TL (a=0) or BL (a=1)), TR,BR (lab B, one charge -1).
Links: t (TL->TR), b (BL->BR), L (TL->BL), R (TR->BR).  Gauss: e_t+e_b=1,
  E_L = (1-a) - e,  E_b = 1-e,  E_R = e-(1-b),  E_t = e.   Physical basis |a,b,e>.
H = g2/2 sum E^2 - K/2 (P+P^dag) - w/2 (X_a + X_b)   (w = dressed hopping inside each lab)
Dephasing: sum_l gamma_l D[E_l].  Exact Liouvillian exponential action (scipy expm_multiply)."""
import numpy as np, scipy.sparse as sp, sys
from scipy.sparse.linalg import expm_multiply
from common import neg
def build(g2,K,w,es,ring=False):
    n=len(es); I2=sp.identity(2);In=sp.identity(n)
    a=sp.kron(sp.kron(sp.diags([0.,1.]),I2),In); b=sp.kron(sp.kron(I2,sp.diags([0.,1.])),In)
    e=sp.kron(sp.kron(I2,I2),sp.diags(np.array(es,float))); one=sp.identity(4*n)
    U=np.eye(n,k=-1)
    if ring: U[0,-1]=1
    E=dict(t=e,b=one-e,L=one-a-e,R=e-one+b)
    if ring:
        N=n; wrap=lambda d:(np.round(d).astype(int)+N//2)%N-N//2
        E={k:sp.diags(wrap(v.diagonal()).astype(float)) for k,v in E.items()}
    X=sp.csr_matrix([[0,1.],[1,0]])
    H=g2/2*sum(v@v for v in E.values())-K/2*sp.kron(sp.identity(4),U+U.T)
    H=H-w/2*(sp.kron(sp.kron(X,I2),In)+sp.kron(sp.kron(I2,X),In))
    return H.tocsr(),E
def liou(H,Ls):
    d=H.shape[0];I=sp.identity(d)
    G=-1j*(sp.kron(H,I)-sp.kron(I,H.T))
    for gam,L in Ls:
        if gam: G=G+gam*(sp.kron(L,L.conj())-.5*sp.kron(L.conj().T@L,I)-.5*sp.kron(I,(L.conj().T@L).T))
    return G.tocsr()
def field0(es,g2,K):
    """field prepared in ground state for the A,B-averaged potential: independent of a,b"""
    e=np.array(es,float);V=g2/2*(e**2+(1-e)**2+(.5-e)**2*2)
    h=np.diag(V)-K/2*(np.eye(len(es),k=1)+np.eye(len(es),k=-1));return np.linalg.eigh(h)[1][:,0]
def negs(rho,n):
    r=rho.reshape(2,2,n,2,2,n)
    dressed=neg(np.einsum('abeABe->abAB',r).reshape(4,4),2,2)               # e traced (field is environment)
    centre=sum(neg(r[:,:,k,:,:,k].reshape(4,4),2,2) for k in range(n))       # electric centre
    full=np.zeros((2,n,2,n,2,n,2,n),complex)                                 # extended: e copied to both sides
    for k in range(n):
        for l in range(n): full[:,k,:,k,:,l,:,l]=r[:,:,k,:,:,l]
    ext=neg(full.reshape(4*n*n,4*n*n),2*n,2*n)
    # other dressing: A's string goes the long way round, |a,b,e>=|a,b,e'=e+a>
    s=np.zeros((2,2,n+1,2,2,n+1),complex)
    for a in range(2):
        for A in range(2): s[a,:,a:a+n,A,:,A:A+n]=r[a,:,:,A,:,:]
    alt=neg(np.einsum('abeABe->abAB',s).reshape(4,4),2,2)
    bare=neg(np.diag(np.einsum('abeabe->ab',r).real.ravel()),2,2)
    return dressed,centre,ext,alt,bare
def run(g2,K,w,es,gi,go,t,ring=False,phi=None):
    H,E=build(g2,K,w,es,ring);n=len(es)
    phi=field0(es,g2,K) if phi is None else phi
    psi=np.kron(np.ones(4)/2,phi); r0=np.outer(psi,psi).astype(complex).ravel()
    G=liou(H,[(gi,E['t']),(gi,E['b']),(go,E['L']),(go,E['R'])])
    return expm_multiply(G*t,r0).reshape(4*n,4*n)
if __name__=="__main__":
    es=list(range(-2,4));n=len(es)
    print("g2=1,K=1,w=0.  columns: dressed, centre, extended, alt-dressing, bare matter")
    for t in (0.,1.,2.,4.): print("t=%g quantum"%t,np.round(negs(run(1,1,0,es,0,0,t),n),5))
    print("max over t in (0.5..12): dressed and centre negativity against dephasing")
    ts=np.arange(.5,12.1,.5)
    for lab,sel in (("interface only",(1,0)),("own links only",(0,1)),("all links",(1,1))):
        for gam in (0,.01,.03,.1,.3,1,3,10):
            v=[]
            H,E=build(1,1,0,es);G=liou(H,[(gam*sel[0],E['t']),(gam*sel[0],E['b']),(gam*sel[1],E['L']),(gam*sel[1],E['R'])])
            psi=np.kron(np.ones(4)/2,field0(es,1,1));r=np.outer(psi,psi).astype(complex).ravel()
            for t in ts:
                r=expm_multiply(G*.5,r); v.append(negs(r.reshape(4*n,4*n),n)[:2])
            v=np.array(v);print("%-15s gamma=%-5g dressed %.6f (t=%g) centre %.6f (t=%g)"%(lab,gam,v[:,0].max(),ts[v[:,0].argmax()],v[:,1].max(),ts[v[:,1].argmax()]))
    print("strict classical: full dephasing of interface flux after every step dt, T=4 (centre negativity)")
    from scipy.linalg import expm
    H,E=build(1,1,0,es);HE=H.diagonal();psi=np.kron(np.ones(4)/2,field0(es,1,1));r0=np.outer(psi,psi).astype(complex)
    ed=E['t'].diagonal();mask=(ed[:,None]==ed[None,:])
    for ns in (1,2,4,8,16,32,64):
        dt=4/ns;U=expm(-1j*dt*H.toarray());Hm=H.toarray()-np.diag(HE);Us=expm(-1j*dt*Hm)@np.diag(np.exp(-1j*dt*HE))
        out=[]
        for V in (U,Us):
            r=r0*mask
            for _ in range(ns): r=(V@r@V.conj().T)*mask
            out.append(negs(r,n)[1])
        print("steps %3d dt %.4f  exact joint step %.3e   locally split step %.3e"%(ns,dt,*out))
