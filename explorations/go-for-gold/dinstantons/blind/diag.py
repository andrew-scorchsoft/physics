from ais import *
import glob
for f in sorted(glob.glob('out_*.pt')):
    k=int(f.split('_')[1]); m=Model(k); a,ph,B=torch.load(f)
    w=(a-a.max()).exp();w=w/w.sum(); aa,chi,ww=m.split(B)
    W=torch.einsum('xai,cab,xbi->xc',ww.conj(),tau,ww).real; W2=(W**2).sum(1); S=m.bos(B)
    n=k*k; ar=(aa[:,:,:n-1]**2).sum((1,2)).sqrt(); cr=(chi[:,:,:n-1]**2).sum((1,2)).sqrt(); c0=chi[:,:,-1].norm(dim=1)
    ess=1/(w**2).sum()
    g=lambda x:"%.2f+-%.2f (unw %.2f)"%((w*x).sum(),((w*(x-(w*x).sum()))**2).sum().sqrt(),x.mean())
    print(f,"\n  S",g(S),"TrW^2 (exp %d)"%(24*k),g(W2),"a_rel",g(ar),"max %.1f"%ar.max(),"chi_rel",g(cr),"max %.1f"%cr.max(),"chi_0",g(c0),"max %.1f"%c0.max())
