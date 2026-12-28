from n1 import *
import scipy.linalg as sl
d=pickle.load(open('sol/n1rows.pkl','rb')); light.NN=1
for nt in (24,30):
    g=mk(12,nt,d['al'],(.6,.3,.5),q=d['q']); 
    kh=sorted(d['H']); 
    for a in (.65,.75,.85,1.,1.2,1.5,1.8):
        k=min(kh,key=lambda x:abs(x-a)); g0=mk(12,d['nt'],d['al'],(.6,.3,.5),q=d['q']); u=regrid(g0,np.repeat(d['H'][k][None],12,0),g)[-1]; u=rowsolve(g,k,u); U=np.repeat(u[None],12,0); mu=g.mu; g.mu=np.ones(12); _,_,c=g.F(U,k,True); g.mu=mu
        I1=np.eye(nt)[1:]; C=c[:,:,:,-1]; f=lambda M:np.transpose(M,(2,0,3,1)).reshape((nt-1)*nf,nt*nf)[:,nf:]
        A0=f(C[0][:,:,:,None]*I1+C[1][:,:,:,None]*g.Dz[1:]+C[3][:,:,:,None]*g.Dzz[1:]); A1=f(C[2][:,:,:,None]*I1+C[4][:,:,:,None]*g.Dz[1:]); A2=f(C[5][:,:,:,None]*I1); n=len(A0)
        E=np.block([[np.zeros((n,n)),np.eye(n)],[-A0,-A1]]); M=np.block([[np.eye(n),np.zeros((n,n))],[np.zeros((n,n)),A2]]); sc=1/np.abs(E[n:]).max(1); E[n:]*=sc[:,None]; M[n:]*=sc[:,None]
        w=sl.eigvals(E,M); w=w[np.isfinite(w)&(np.abs(w)<4)]; w=w[np.argsort(w.real)]; print(nt,'a %.2f'%k,' '.join('%.3f%+.3fi'%(x.real,x.imag) if abs(x.imag)>1e-6 else '%.4f'%x.real for x in w if -2.5<x.real<2.6),flush=True)
