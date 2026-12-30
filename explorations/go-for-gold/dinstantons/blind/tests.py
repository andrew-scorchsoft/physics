from mm import *
torch.manual_seed(1)
print("Clifford sign",SGN)
for k in (1,2,3):
    m=Model(k); B=torch.randn(4,m.dim); M=m.ferm(B)
    print(k,m.dim,m.nf,"antisym",(M+M.transpose(1,2)).abs().max().item())
    pf=pfaff(M); print(" pf^2/det",(pf**2/torch.linalg.det(M)))
    print(" phase",pf/pf.abs(), "S",m.bos(B)); 
    if k==1:
        a,chi,w=m.split(B); print(" pf/(wbar w)^4",pf/((w.abs()**2).sum((1,2)))**4)
    # adjoint moment-map potential vs -1/8 Tr[a,a]^2
    B2=B.clone(); B2[:,4*(k*k-1):]=0; a,_,_=m.split(B2)
    aa=torch.einsum('abc,xpa,xqb->xpqc',m.f,a,a); print(" adj D-term check",m.bos(B2)-(aa**2).sum((1,2,3))/8)
    # SU(k) gauge invariance and SO(6) rotation of |Pf|
    X=torch.randn(6,6);R=torch.linalg.matrix_exp(X-X.T)
    n=k*k;B3=B.clone();chi=B[:,4*(n-1):4*(n-1)+6*n].reshape(-1,6,n);B3[:,4*(n-1):4*(n-1)+6*n]=torch.einsum('pq,xqa->xpa',R,chi).reshape(4,-1)
    print(" SO6 ratio",pfaff(m.ferm(B3))/pf)
    # SU(2)_R: w->U w, a sigma -> a sigma U^T
    H=torch.randn(2,2,dtype=cd);H=H+H.conj().T;H=H-torch.eye(2)*torch.trace(H)/2;U=torch.linalg.matrix_exp(1j*H)
    a,chi,w=m.split(B); asg=torch.einsum('xmb,mpd,ed->xpeb',a.to(cd),sigmu,U)
    an=0.5*torch.einsum('xpeb,mpe->xmb',asg,sigmu.conj()); wn=torch.einsum('de,xei->xdi',U,w)
    B4=B.clone(); B4[:,:4*(n-1)]=an.real[:,:,:n-1].reshape(4,-1); B4[:,4*(n-1)+6*n:]=torch.stack([wn.real,wn.imag],1).reshape(4,-1)
    print(" SU2R ratio pf",pfaff(m.ferm(B4))/pf," dS",m.bos(B4)-m.bos(B), "imag",an.imag.abs().max().item())
