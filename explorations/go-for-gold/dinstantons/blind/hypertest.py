# Hyper couplings with R=adjoint must reproduce the 10D adjoint Yukawas (fixes all relative signs)
from mm import *
torch.manual_seed(3)
for k in (2,3):
    m=Model(k); n=k*k; B=torch.randn(1,m.dim); a,chi,w=m.split(B); M=m.ferm(B)[0]
    fT=-1j*m.f.to(cd); q=torch.einsum('xmb,md->xdb',a.to(cd),sigmu[:,0,:])[0]
    L1=-torch.einsum('tij,dj,AB->AidBt',fT,q,torch.eye(4,dtype=cd)).reshape(4*n,8*n)
    L2=-torch.einsum('de,ei,tij,AB->AjdBt',eps2,q.conj(),fT,torch.eye(4,dtype=cd)).reshape(4*n,8*n)
    MX=-2*torch.einsum('pAB,pm,mij->AiBj',Sig,chi[0].to(cd),fT).reshape(4*n,4*n)
    keep=[i*n+c for i in range(4) for c in range(n-1)]; na=8*(n-1)
    print(k,(M[:na//2,na:na+8*n]+L1[keep]).abs().max().item(),(M[na//2:na,na:na+8*n]+L2[keep]).abs().max().item(),(M[:na//2,na//2:na]-MX[keep][:,keep]).abs().max().item())
    pf=pfaff(m.ferm(torch.randn(50,m.dim)));print("  phases Re: min %.3f mean %.3f"%((pf/pf.abs()).real.min(),(pf/pf.abs()).real.mean()))
# note: overall sign of (L1,L2) together is removable by lambda->-lambda with M invariant otherwise; only sign(L1*L2*MX) matters
