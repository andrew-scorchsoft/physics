"""(2): inf V0/|w|^4 for k=2,3,4 ; (1): inf of V0/(V_A+V_B+|T_x Y + (w_A w_B^*)|^2) for a k=3=2+1 split at centre distance 1, inner size e, off-block size e^2.
torch-free: analytic gradient through complex matrices."""
import numpy as np
from scipy.optimize import minimize
import sys; sys.path.insert(0,'..'); from paths import SAMPLER as SRC
n={}; exec(open(SRC).read().split('eye = np.eye(44)')[0],n)
tau=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]); Qs=(1,-1,1); com=lambda a,b:a@b-b@a
rng=np.random.default_rng(4)
def mom(a,w):
    W=np.einsum('cde,di,ej->cji',tau,w.conj(),w)
    P=np.array([Qs[i]*2j*(com(a[i],a[3])-com(a[(i+1)%3],a[(i+2)%3])) for i in range(3)]); return W,P
def V(a,h,w,parts=False,sg=1):
    W,P=mom(a,w); return (abs(W+sg*P)**2).sum()/16+2*sum((abs(com(x,y))**2).sum() for x in h for y in h)+sum((abs(com(x,y))**2).sum() for x in h for y in a)+sum((abs(x@w[d])**2).sum() for x in h for d in range(2))
a,h,w=n['split'](rng.normal(size=44)); T=n['T']; x=np.r_[a.ravel(),h.ravel(),w.real.ravel(),w.imag.ravel()]
A=np.einsum('it,tkl->ikl',a,T[:3]);H=np.einsum('it,tkl->ikl',h,T); print('V check vs sampler (needs 0):',V(A,H,w)-(n['quad'](x)**2).sum())
def herm(z,k): z=z.reshape(-1,k,k); return np.tril(z)+np.tril(z,-1).transpose(0,2,1)*0+0j if False else (np.triu(z)+np.triu(z,1).transpose(0,2,1))/2**.5+1j*(np.tril(z,-1)-np.tril(z,-1).transpose(0,2,1))/2**.5
def mingrad(fun,x0,it=200):
    return minimize(fun,x0,method='L-BFGS-B',options=dict(maxiter=it,maxfun=10**7))
# (2) chi=0 is optimal; only (a,w); gradient by complex adjoint
def f2(z,k):
    a=herm(z[:4*k*k],k); w=(z[4*k*k:4*k*k+2*k]+1j*z[4*k*k+2*k:]).reshape(2,k); return a,w
def obj(z,k,sg=1):
    a,w=f2(z,k); W,P=mom(a,w); M=W+sg*P; N=(abs(w)**2).sum(); v=(abs(M)**2).sum()/16
    # dv = Re tr(2M/16 dM); M hermitian
    G=2*M/16; ga=np.zeros((4,k,k),complex)
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3; q=sg*Qs[i]*2j   # tr G [da,b] = tr da [b,G]
        ga[i]+=q*com(a[3],G[i]); ga[3]+=q*com(G[i],a[i]); ga[j]-=q*com(a[l],G[i]); ga[l]-=q*com(G[i],a[j])
    gw=2*np.einsum('cij,cde,ej->di',G,tau,w)   # d/dw*  (real grad = 2* .. /1)
    g=np.zeros_like(z); s=2**.5
    m=ga.transpose(0,2,1)  # dv=Re sum m_kl da_kl
    up=np.triu(m)+np.triu(m.transpose(0,2,1),1)*1; gr=np.triu((m+m.transpose(0,2,1)).real,1)/s+np.array([np.diag(np.diag(q)).real for q in m])/s
    lo=np.tril((1j*(m-m.transpose(0,2,1))).real,-1)/s
    g[:4*k*k]=(gr+lo).ravel(); g[4*k*k:4*k*k+2*k]=gw.real.ravel(); g[4*k*k+2*k:]=gw.imag.ravel()
    gN=np.r_[np.zeros(4*k*k),2*z[4*k*k:]]; return v/N**2,g/N**2-2*v/N**3*gN
z=rng.normal(size=4*9+12); e=1e-6; g=obj(z,3)[1]; num=np.array([(obj(z+e*u,3)[0]-obj(z-e*u,3)[0])/2/e for u in np.eye(len(z))]); print('grad err',abs(g-num).max())
for k in (() if 'one' in __import__('sys').argv else (1,2,3,4)):
    b=[]
    for sc in (.3,1,3,10,30):
        for _ in range(12):
            z0=rng.normal(size=4*k*k+4*k); z0[:4*k*k]*=sc; b.append(minimize(obj,z0,args=(k,),jac=True,method='L-BFGS-B',options=dict(maxiter=1500)).fun)
    c=min(minimize(obj,np.r_[2*rng.normal(size=4*k*k),rng.normal(size=4*k)],args=(k,-1),jac=True,method='L-BFGS-B',options=dict(maxiter=1500)).fun for _ in range(8))
    print(f'k={k}: inf V0/|w|^4 = {min(b):.6f}   control wrong W/B sign: {c:.2e}',flush=True)
# (1): split tests. blocks sizes ks, types 'n'/'f'; exact formula D = sum V_A + |lin off-diag incl. w_A w_B^*|^2 + |chi_x w_far|^2
def test(ks,ty,eps,trials=4,it=60):
    K=sum(ks); st=np.cumsum([0]+ks); blk=[slice(st[i],st[i+1]) for i in range(len(ks))]; best=[]
    for t in range(trials):
        cen=rng.normal(size=(len(ks),10)); cen/=np.linalg.norm(cen,axis=1)[:,None]
        for i,c in enumerate(ty):
            if c=='n': cen[i,4:]=0
        ha=np.zeros((10,K,K),complex)
        for i,b in enumerate(blk): ha[:,b,b]=cen[i][:,None,None]*np.eye(ks[i])
        mask=np.zeros((K,K)); 
        for b in blk: mask[b,b]=1
        far=np.concatenate([np.full(ks[i],ty[i]=='f') for i in range(len(ks))])
        # size scaling: inner fields e, off-block e^2 (natural), far w e^2
        def split(z):
            X=herm(z[:10*K*K],K); w=(z[10*K*K:10*K*K+2*K]+1j*z[10*K*K+2*K:]).reshape(2,K)
            In=X*mask*eps; Y=X*(1-mask)*eps**2
            # impose slice cen_AB.Y_AB=0
            for i in range(len(ks)):
                for j in range(len(ks)):
                    if i!=j:
                        x=cen[i]-cen[j]; y=Y[:,blk[i],blk[j]]; Y[:,blk[i],blk[j]]=y-x[:,None,None]*np.einsum('m,mkl->kl',x,y)/(x@x)
            return In,Y,w*np.where(far,eps**2,eps)
        def ratio(z):
            In,Y,w=split(z); X=ha+In+Y; v=V(X[:4],X[4:],w)
            D=0
            for i,b in enumerate(blk):
                D+=V(In[:4,b,b],In[4:,b,b],w[:,b]*(ty[i]=='n'))
            W,_=mom(X[:4],w); W=W*(1-mask)*np.outer(~far,~far); 
            h0=ha
            P=np.array([Qs[i]*2j*(com(h0[i],Y[3])+com(Y[i],h0[3])-com(h0[(i+1)%3],Y[(i+2)%3])-com(Y[(i+1)%3],h0[(i+2)%3])) for i in range(3)])
            D+=(abs(W+P)**2).sum()/16+2*sum((abs(com(h0[4+i],Y[4+j])+com(Y[4+i],h0[4+j]))**2).sum() for i in range(6) for j in range(6))+sum((abs(com(h0[4+i],Y[j])+com(Y[4+i],h0[j]))**2).sum() for i in range(6) for j in range(4))
            D+=sum((abs(h0[4+i]@w[d])**2).sum() for i in range(6) for d in range(2))
            return v/D
        r=min((minimize(ratio,rng.normal(size=10*K*K+4*K)*s,method='L-BFGS-B',bounds=[(-2,2)]*(10*K*K+4*K),options=dict(maxiter=it,maxfun=10**7)).fun for s in (1,)),default=9)
        best.append(r)
    return min(best)
import time
for ks,ty in (([1,1],'nn'),([1,1],'nf'),([2,1],'nn'),([2,1],'nf'),([1,2],'nf')):
    t0=time.time(); print(ks,ty,{e:round(test(ks,ty,e,1 if sum(ks)>2 else 2,15 if sum(ks)>2 else 40),4) for e in (.03,.01,.003)},round(time.time()-t0,1),flush=True)
