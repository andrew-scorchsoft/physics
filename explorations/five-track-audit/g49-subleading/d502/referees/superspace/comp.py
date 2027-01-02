"""Component evaluation of F-terms (theta^4) and D-terms (theta^8) at numeric bosonic points through the nilpotent flow."""
from eng import *
def load(f,G):
    k=f['D',0,0].shape[0]; N=f['w',0].shape[0]; o={n:G.const(v) for n,v in f.items()}
    for A in range(4): o['mu',A]=G.zero(N,1); o['mub',A]=G.zero(1,N)
    for a in(0,1):
        for A in range(4): o['la',a,A]=G.zero(k,k)
    return o
def model(k,G,adj=True):
    M=Model(k,G,adj,-.25,-.5) if not G.mod else Model(k,G,adj,-pow(4,P-2,P)%P,-pow(2,P-2,P)%P); return M
def Fflow(f,k,u,adj=True,y=None,mod=False):
    """theta.D^- flow: g_aA=theta_A y_a with y_a u_a=1; u=(u_0,u_1) contracts w_a u_a"""
    G=Alg(4,mod); M=model(k,G,adj)
    if y is None: y=np.conj(u)/np.vdot(u,u)
    g=[[G.gen(A,[[y[a]]]) for A in range(4)] for a in(0,1)]
    return G,M,M.flow(load(f,G),g,4)
def plus(M,F,u):
    """q+=u_a w_a, qb+=u_a wb_a split into fundamental and adjoint (k x k) pieces; D++ = D_ab u_a u_b"""
    G=M.G;k=M.k;n=1<<G.n
    q=G.red(u[0]*F['w',0]+u[1]*F['w',1]); qb=G.red(u[0]*F['wb',0]+u[1]*F['wb',1])
    w=q[:,:k]; wb=qb[:,:,:k]
    v=q[:,k:].reshape(n,k,k) if M.adj else None; vb=None
    if M.adj: vb=np.swapaxes(qb[:,:,k:].reshape(n,k,k),1,2)   # wb.R.w = tr(vb [M,v]) with vb_{lk}=row
    D=G.red(u[0]*u[0]*F['D',0,0]+2*u[0]*u[1]*F['D',0,1]+u[1]*u[1]*F['D',1,1])
    return w,wb,v,vb,D
def tr(x): return np.einsum('nii->n',x)[:,None,None]
def Fterms(M,F,u):
    G=M.G;m=G.mul;w,wb,v,vb,D=plus(M,F,u); R={}
    j=m(w,wb)
    R['jj']=tr(m(j,j));R['trD^2']=m(tr(D),tr(D));R['DD']=tr(m(D,D)); R['Dj']=tr(m(D,j)); R['trD trj']=m(tr(D),tr(j))
    if M.adj:
        c=G.red(m(v,vb)-m(vb,v))
        R['jm']=tr(m(j,c));R['mm']=tr(m(c,c));R['Dm']=tr(m(D,c))
    return R
def top(R): return {n:x[-1,0,0] for n,x in R.items()}
