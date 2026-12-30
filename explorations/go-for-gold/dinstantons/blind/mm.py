# Direct AIS+HMC evaluation of the UNDEFORMED matrix integral Z_k (C_{D2}=1), no localisation.
import torch, math, sys, itertools
torch.set_default_dtype(torch.float64); cd=torch.complex128
eps2=torch.tensor([[0,1],[-1,0]],dtype=cd)
tau=torch.tensor([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],dtype=cd)
def thooft(sd):
    e=torch.zeros(3,4,4,dtype=cd)
    for c,(i,j) in enumerate([(1,2),(2,0),(0,1)]):
        e[c,i,j]=1;e[c,j,i]=-1;e[c,c,3]=sd;e[c,3,c]=-sd
    return e
et,eb=thooft(1),thooft(-1)
Sig=torch.cat([et,1j*eb]); SigB=torch.cat([-et,1j*eb])     # Sig(v) SigB(v)=v^2
sigmu=torch.cat([1j*tau,torch.eye(2,dtype=cd)[None]])       # a_{alpha alphadot}=a_mu sigmu
SGN=None
def gam(sgn):
    # basis: theta_{alpha A} (8), lambda_{alphadot A} (8); returns G[M] M=0..3 mu, 4..9 a
    G=torch.zeros(10,16,16,dtype=cd)
    I4=torch.eye(4,dtype=cd)
    for m in range(4):
        b=torch.kron(sigmu[m],I4); G[m,:8,8:]=b; G[m,8:,:8]=b.T
    for a in range(6):
        G[4+a,:8,:8]=torch.kron(eps2,Sig[a]); G[4+a,8:,8:]=sgn*torch.kron(eps2,SigB[a])
    return G
for s in (1,-1):
    G=gam(s); v=torch.randn(10); d=torch.linalg.det(torch.einsum('m,mij->ij',v.to(cd),G))
    if abs(d-(v@v)**8)<1e-8*abs(d): SGN=s
assert SGN is not None, "Clifford fail"
G10=gam(SGN)
def gens(k):
    g=[]
    for i in range(k):
        for j in range(i+1,k):
            m=torch.zeros(k,k,dtype=cd);m[i,j]=m[j,i]=1/math.sqrt(2);g.append(m)
            m=torch.zeros(k,k,dtype=cd);m[i,j]=-1j/math.sqrt(2);m[j,i]=1j/math.sqrt(2);g.append(m)
    for l in range(1,k):
        m=torch.zeros(k,k,dtype=cd)
        for i in range(l):m[i,i]=1
        m[l,l]=-l; g.append(m/math.sqrt(l*(l+1)))
    g.append(torch.eye(k,dtype=cd)/math.sqrt(k))  # last = U(1)
    return torch.stack(g)
class Model:
    def __init__(s,k,zeta=0.):
        s.k=k; s.t=gens(k); s.n=k*k; n=s.n; s.zeta=zeta
        s.f=torch.einsum('aij,bjk,cki->abc',s.t,s.t,s.t); s.f=(-1j*(s.f-s.f.transpose(0,1))).real # [ta,tb]=i f tc
        s.dim=4*(n-1)+6*n+4*k
        s.nf=8*(n-1)+8*n+8*k
        s.sigR=sigmu
    def split(s,B):
        n,k=s.n,s.k; b=B.shape[0]
        a=torch.cat([B[:,:4*(n-1)].reshape(b,4,n-1),torch.zeros(b,4,1)],2)
        chi=B[:,4*(n-1):4*(n-1)+6*n].reshape(b,6,n)
        w=B[:,4*(n-1)+6*n:].reshape(b,2,2,k); return a,chi,torch.complex(w[:,0],w[:,1])  # w[b,alphadot,i]
    def bos(s,B):
        a,chi,w=s.split(B)
        cc=torch.einsum('abc,xpa,xqb->xpqc',s.f,chi,chi); ca=torch.einsum('abc,xpa,xqb->xpqc',s.f,chi,a)
        S=2*(cc**2).sum((1,2,3))+(ca**2).sum((1,2,3))
        X=torch.einsum('xpa,aij->xpij',chi.to(cd),s.t); Xw=torch.einsum('xpij,xaj->xpai',X,w)
        S=S+(Xw.abs()**2).sum((1,2,3))
        W=torch.einsum('xai,cab,tij,xbj->xct',w.conj(),tau,s.t,w).real
        # adjoint moment map: q_alphadot = first row of a_mu sigma^mu
        q=torch.einsum('xmb,md->xdb',a.to(cd),sigmu[:,0,:])
        Wa=torch.einsum('xdb,cde,abg,xeg->xca',q.conj(),tau,-1j*s.f.to(cd),q).real
        D=W+Wa; 
        if s.zeta: D=D.clone(); D[:,2,-1]=D[:,2,-1]-s.zeta*math.sqrt(s.k)
        return S+(D**2).sum((1,2))/16
    def ferm(s,B):
        # S_F = 1/2 Psi M Psi, Psi=(theta[8 x (n-1)], lambda[8 x n], mubar[4k], mu[4k])
        n,k=s.n,s.k; a,chi,w=s.split(B); b=B.shape[0]
        fT=-1j*s.f.to(cd)       # (T^a)_{bc}
        # -Tr(1/2 G^mu th[a,th] + G^a th[chi,th]) ; Tr t^b[t^m,t^c]=(T^m)_{bc}
        Aad=torch.einsum('xpm,mbc->xpbc',a.to(cd),fT); Cad=torch.einsum('xpm,mbc->xpbc',chi.to(cd),fT)
        M16=-(torch.einsum('mij,xmbc->xibjc',G10[:4],Aad)+2*torch.einsum('mij,xmbc->xibjc',G10[4:],Cad))
        M16=M16.reshape(b,16*n,16*n)
        keep=[i*n+c for i in range(16) for c in range(n) if not(i<8 and c==n-1)]
        A=M16[:,keep][:,:,keep]; na=len(keep)
        M=torch.zeros(b,s.nf,s.nf,dtype=cd); 
        # hyper couplings, obtained by same formula with R=fund
        # lambda index: order alphadot(2) x A(4) x gen(n)
        off=8*(n-1)
        qw=torch.einsum('tij,xdj->xdti',s.t,w)          # T^a w_d  -> row i of mubar
        wq=torch.einsum('xei,tij->xetj',w.conj(),s.t)   # wbar_e T^a
        wq=torch.einsum('de,xetj->xdtj',eps2,wq)
        I4=torch.eye(4,dtype=cd)
        # term: - mubar^A_i (T^a w_d)_i lambda_{dA}^a  - eps_{de} (wbar_e T^a)_j mu^A_j lambda_{dA}^a
        L1=-torch.einsum('xdti,AB->xAidBt',qw,I4).reshape(b,4*k,8*n)
        L2=-torch.einsum('xdtj,AB->xAjdBt',wq,I4).reshape(b,4*k,8*n)
        Xf=torch.einsum('xpm,mij->xpij',chi.to(cd),s.t)
        MX=-2*torch.einsum('pAB,xpij->xAiBj',Sig,Xf).reshape(b,4*k,4*k)
        i1=slice(na,na+4*k); i2=slice(na+4*k,na+8*k); il=slice(off,off+8*n)
        M=torch.cat([torch.cat([A,torch.zeros(b,na,8*k,dtype=cd)],2),torch.zeros(b,8*k,na+8*k,dtype=cd)],1)
        U=torch.zeros_like(M); 
        U[:,i1,il]=L1; U[:,i2,il]=L2; U[:,i1,i2]=MX
        return M+U-U.transpose(1,2)
    def logabs(s,B): return 0.5*torch.linalg.slogdet(s.ferm(B))[1]
def pfaff(M):
    M=M.clone(); b,n,_=M.shape; r=torch.arange(b); pf=torch.ones(b,dtype=cd)
    for i in range(0,n-1,2):
        p=M[:,i,i+1:].abs().argmax(1)+i+1
        sw=p!=i+1
        a=M[r,i+1].clone(); c=M[r,p].clone(); M[r,i+1]=c; M[r,p]=a
        a=M[r,:,i+1].clone(); c=M[r,:,p].clone(); M[r,:,i+1]=c; M[r,:,p]=a
        pf=pf*torch.where(sw,-1.,1.)
        d=M[:,i,i+1]; pf=pf*d
        if i+2<n:
            u=M[:,i,i+2:]/d[:,None]; v=M[:,i+1,i+2:]
            M[:,i+2:,i+2:]-= u[:,:,None]*v[:,None,:]-v[:,:,None]*u[:,None,:]
    return pf
