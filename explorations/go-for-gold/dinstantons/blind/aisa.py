from mm import *
import time
# blocks: a_rel, then chi generator-ordered handled via explicit list
VAR=torch.load('var.pt')
BL={2:[1]*44}
def run(k,N,T,L,seed,s2=0.5,zeta=0.,eps0=0.12,pw=2.0):
    torch.manual_seed(seed); m=Model(k,zeta)
    def U(B):  # -log target
        return m.bos(B)-m.logabs(B)
    s2=VAR.repeat_interleave(torch.tensor([4*(k*k-1),0,0,4*k] if 0 else BL[k]))*s2; sc=(s2/s2.mean()).sqrt(); B=torch.randn(N,m.dim)*s2.sqrt()
    logZ0=0.5*torch.log(2*math.pi*s2).sum().item()
    lam=(torch.linspace(0,1,T+1)**pw).tolist(); lw=torch.zeros(N); eps=torch.full((N,),eps0)
    T_=(m.ferm(torch.eye(m.dim))-m.ferm(torch.zeros(1,m.dim))).reshape(m.dim,-1); nf=m.nf
    TT=T_.reshape(m.dim,nf,nf).transpose(1,2).reshape(m.dim,-1).T.contiguous()
    chk=torch.randn(2,m.dim); assert (m.ferm(chk).reshape(2,-1)-chk.to(cd)@T_).abs().max()<1e-10
    def ug(B):
        B=B.detach().requires_grad_(True); s=m.bos(B); g,=torch.autograd.grad(s.sum(),B)
        with torch.no_grad():
            M=(B.to(cd)@T_).reshape(-1,nf,nf); LU,pv,info=torch.linalg.lu_factor_ex(M)
            ld=torch.diagonal(LU,dim1=1,dim2=2).abs().log().sum(1)
            Mi=torch.linalg.lu_solve(LU,pv,torch.eye(nf,dtype=cd).expand(M.shape[0],nf,nf))
            return s.detach()-0.5*ld, g-0.5*(Mi.reshape(-1,nf*nf)@TT).real
    u,g=ug(B); acc=0
    for t in range(1,T+1):
        l=lam[t]; lw-= (l-lam[t-1])*(u-(B*B/(2*s2)).sum(1))
        e=(eps*(0.7+0.6*torch.rand(N)))[:,None]*sc[None,:]
        p=torch.randn_like(B); H0=(1-l)*(B*B/(2*s2)).sum(1)+l*u+0.5*(p*p).sum(1)
        X=B;ux=u;gx=g
        for _ in range(L):
            p=p-0.5*e*((1-l)*X/s2+l*gx); X=X+e*p; ux,gx=ug(X); p=p-0.5*e*((1-l)*X/s2+l*gx)
        H1=(1-l)*(X*X/(2*s2)).sum(1)+l*ux+0.5*(p*p).sum(1)
        ok=(torch.rand(N).log()<H0-H1)&torch.isfinite(H1)
        B=torch.where(ok[:,None],X,B);u=torch.where(ok,ux,u);g=torch.where(ok[:,None],gx,g)
        ar=ok.double().mean().item(); eps=eps*(1.0+0.1*(ar-0.75)); acc+=ar
    pf=pfaff(m.ferm(B)); ph=pf/pf.abs()
    const=2*k*math.log(4)/2   # d^{4k}w = 4^k * real measure
    a=lw+logZ0+k*math.log(4)
    return a,ph,B,acc/T,m
def summary(a,ph,ref,tag):
    c=a.max(); w=(a-c).exp(); z=(w*ph.real).mean(); im=(w*ph.imag).mean()
    f=math.exp(c.item()-ref); err=(w*ph.real).std()/math.sqrt(len(w)); ess=(w.sum()**2/(w**2).sum()).item()
    print(tag,"Z/ref = %.4f +- %.4f  imag %.4f  phase %.4f ESS %.0f/%d"%(z*f,err*f,im*f,(w*ph.real).sum()/w.sum(),ess,len(w)),flush=True)
    return (z*f).item(),(err*f).item()
def ref(k): # paper's formula for Z_k with C=1, WITHOUT the p(k) (or sigma_{-1}) factor
    vol={1:0.0,2:math.log(2**1.5*math.pi**2)}
    # Vol SU(k) (trace metric, t^a normalised Tr=1) = sqrt(k) (2 pi)^{(k^2+k-2)/2}/prod_{i<k} i!
    lv=0.5*math.log(k)+0.5*(k*k+k-2)*math.log(2*math.pi)-sum(math.lgamma(i+1) for i in range(1,k))-math.log(k)
    if k in vol: assert abs(vol[k]-lv)<1e-12,(vol[k],lv)
    return (3*k*k+6*k-3)*math.log(2)+(4.5*k*k+2*k-1)*math.log(math.pi)+0.5*math.log(k)+lv
if __name__=="__main__":
    k,N,T,L,seed=map(int,sys.argv[1:6]); s2=float(sys.argv[6]); z=float(sys.argv[7]) if len(sys.argv)>7 else 0.
    torch.set_num_threads(int(sys.argv[8]) if len(sys.argv)>8 else 4)
    t=time.time(); a,ph,B,acc,m=run(k,N,T,L,seed,s2,z)
    summary(a,ph,ref(k),"k=%d N=%d T=%d L=%d seed=%d s2=%.2f zeta=%.1f acc=%.2f t=%.0fs"%(k,N,T,L,seed,s2,z,acc,time.time()-t))
    torch.save((a,ph,B),"aout_%d_%d_%d_%d_%.2f_%.1f.pt"%(k,N,T,seed,s2,z))
