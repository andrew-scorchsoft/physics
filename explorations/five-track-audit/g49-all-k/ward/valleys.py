"""Numerical check of hand power counting on each noncompact valley: slope of E|Pf| * det'^{-1/2} * orbit volume; also for the 70x70 minors; controls."""
import numpy as np
import sys; sys.path.insert(0,'..'); from paths import SAMPLER as SRC
ns={}; exec(open(SRC).read().split('def pf(M)')[0],ns); lin,Q=ns['lin'],ns['Q']
rng=np.random.default_rng(1)
def V(x): return ((np.einsum('i,ijk,j->k',x,Q,x))**2).sum()
def hess(x):
    q=np.einsum('i,ijk,j->k',x,Q,x); J=2*np.einsum('ijk,j->ik',Q,x); return 2*J@J.T+4*np.einsum('ijk,k->ij',Q,q)
def bg(chi1,chi2,A):
    x=np.zeros(44); x[:12].reshape(4,3)[:,2]=A/np.sqrt(2)   # a=diag(A/2,-A/2)
    h=x[12:36].reshape(6,4); h[:,2]=(chi1-chi2)/np.sqrt(2); h[:,3]=(chi1+chi2)/np.sqrt(2); return x
def u(d): v=rng.normal(size=d); return v/np.linalg.norm(v)
d1,d2,da=u(6),u(6),u(4)
cases={
 '(a) all ~R':(lambda R:(R*d1,R*d2,R*da),-36),
 '(b\') chi_cm~R, rel fixed 4':(lambda R:(R*d1+2*d2,R*d1-2*d2,2*da),-12),
 '(c) chi1~R, chi2=3,A fixed':(lambda R:(R*d1,3*d2,da),-24),
 '(c2) chi_i=3, A~R':(lambda R:(3*d1,3*d2,R*da),-12),
 '(e) chi1~R,A~R^2':(lambda R:(R*d1,3*d2,R*R*da),-12-24),
 '(f) chi_cm~R,A~R':(lambda R:(R*d1+d2,R*d1-d2,R*da),-36),
}
def stat(x0,n=300,minors=False,zero_w=False):
    H=hess(x0); w,U=np.linalg.eigh(H); m=w>1e-6*w.max() if False else w>1e-3
    assert abs(V(x0))<1e-12
    if m.sum()!=26: print('massive',m.sum(),end=' ')
    y=(rng.normal(size=(n,m.sum()))/np.sqrt(w[m]))@U[:,m].T
    lp=[];ln=[]
    for z in y:
        M=(lin@(x0+z)).reshape(72,72); s=np.linalg.svd(M,compute_uv=False); lp.append(.5*np.log(s).sum())
        # |70-minor| max ~ |Pf| * max|M^-1|
        if minors: ln.append(lp[-1]+np.log(abs(np.linalg.inv(M)).max()))
    sh=lambda l:np.log(np.mean(np.exp(np.array(l)-max(l))))+max(l)
    L2=np.sum(x0[:12].reshape(4,3)[:,2]**2)+np.sum(x0[12:36].reshape(6,4)[:,2]**2)
    base=-.5*np.log(w[m]).sum()+np.log(L2)
    return sh(lp)+base,(sh(ln)+base if minors else np.nan)
for n,(f,pred) in cases.items():
    Rs=[8,16,32,64,128] if 'R^2' not in str(f) and '(e)' not in n else [6,10,16,24]
    rs=np.log(Rs); v=np.array([stat(bg(*f(R)),200,True) for R in Rs])
    sl=np.diff(v,axis=0)/np.diff(rs)[:,None]
    print(f"{n:32s} predicted {pred}: |Pf| slopes",np.round(sl[:,0],2),"max 70-minor slopes",np.round(sl[:,1],2),flush=True)
