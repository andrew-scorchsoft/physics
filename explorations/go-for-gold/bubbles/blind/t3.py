# (i) kernel lemma  (ii) decomposition F = T(h,h)+sum T(Ga,Ga)/ra^2 + kernel.M  (iii) energy identity 2 pi v M v = E + int |grad u_-|^2
import pickle,glob
from gen import *
rng=np.random.default_rng(3)
sg=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def kern(y):
    r=np.linalg.norm(y,axis=1); s=r[:,None]+r[None]+np.linalg.norm(y[:,None]-y[None],axis=-1); rr=r[:,None]*r[None]
    K=(2*r[:,None]*r[None]+2*y@y.T)/s/(2*rr); A=np.cross(y[:,None],y[None])/(rr*s)[...,None]
    return K,A
w=1
for t in range(500):
    y=rng.normal(size=(8,3))*np.exp(rng.normal(size=(8,1))*2); K,A=kern(y); r=np.linalg.norm(y,axis=1); Rn=np.sqrt(r[:,None]*r[None])
    B=np.einsum('ab,ij->aibj',K*Rn,np.eye(2))+1j*np.einsum('abk,kij->aibj',A*Rn[...,None],sg); w=min(w,np.linalg.eigvalsh(B.reshape(16,16))[0])
print('kernel min eig (8 random pts, 500 trials):',w)
eps=np.array([[0,1],[-1,0]]);mx=0
def dec(x,h,G,X):
    y=x-X;r=np.linalg.norm(y,axis=1);K,A=kern(y);n=len(G);M=Mmat(h,G,X).reshape(n,2,n,2)
    nn=rng.normal(size=3);nn/=np.linalg.norm(nn)
    F=T(h,h)+sum(T(g,g)/q**2 for g,q in zip(G,r))+np.einsum('ab,aibj->ij',K+1j*A@nn,M)
    H=Hx(x[None],h,G,X)[0];o=omega(x[None],G,X)[0]@nn
    return min(abs(F-(T(H,H)+s*1j*o*eps)).max()/abs(F).max() for s in(1,-1))
sm=[]
for k in range(200):
    n=int(rng.integers(2,5));s=sample(rng,n,rng.choice(['B','D','M']),'gen')
    if s: mx=max(mx,dec(rng.normal(size=3),*s[1:]))
print('decomposition max rel err',mx)
def energy(typ,h,G,X,v,N=400):
    a=np.linalg.norm(X[0]-X[1])/2; X=np.array([[0,0,-a],[0,0,a]]); e=1e-5
    g,wg=np.polynomial.legendre.leggauss(N); m=(g+1)/2; nu=np.pi*m; wn=np.pi*wg/2
    mu=14*m**1; wm=14*wg/2
    MU,NU=np.meshgrid(mu,nu,indexing='ij'); W=np.outer(wm,wn)*2*np.pi*a**3*(np.sinh(MU)**2+np.sin(NU)**2)*np.sinh(MU)*np.sin(NU)
    # logarithmic gradients by complex-free analytic differentiation: use exact formulae
    x=np.stack([a*np.sinh(MU)*np.sin(NU),0*MU,a*np.cosh(MU)*np.cos(NU)],-1).reshape(-1,3); W=W.ravel()
    r=np.stack([a*(np.cosh(MU)+np.cos(NU)),a*(np.cosh(MU)-np.cos(NU))],-1).reshape(-1,2)
    d=x[:,None]-X[None]; di=-d/r[...,None]**3   # grad 1/r_a
    H=h+np.einsum('pa,aim->pim',1/r,G); dH=np.einsum('pak,aim->pkim',di,G)
    q=np.einsum('ai,aim->am',v,G); ph=(1/r)@q; dph=np.einsum('pak,am->pkm',di,q)
    A=H[:,:,:2].transpose(0,2,1); Ai=np.linalg.inv(A); L=np.einsum('pmi,pi->pm',Ai,ph[:,:2])
    dL=np.einsum('pmi,pki->pkm',Ai,dph[...,:2]-np.einsum('pkim,pi->pkm',dH[...,:2],L))
    du=np.einsum('pkim,pi->pkm',dH[...,2:],L)+np.einsum('pim,pki->pkm',H[...,2:],dL)-dph[...,2:]
    om=omega_ax=np.zeros_like(x); R=2*a
    om=-2*sp(G[0],G[1])*np.cross(d[:,0],d[:,1])/(r[:,0]*r[:,1]*R*(r.sum(1)+R))[:,None]
    E=np.einsum('pij,pki,pkj->p',T(H,H),dL,dL)+2*np.einsum('pk,pk->p',om,np.cross(dL[...,0],dL[...,1]))
    return W@E,W@(du**2).sum((1,2)),E.min()
print('type  2pi vMv   |  E + int|du-|^2  | E  min integrand')
for k in range(8):
    typ=None
    while typ is None:
        s=sample(rng,2,['B','D','M','B'][k%4],'opt')
        if s and minrho(*s[1:])[0]>0.02: typ,h,G,X=s
    V=frames(G,typ); v=np.array([f@rng.normal(size=f.shape[1]) for f in V])
    E,U,mn=energy(typ,h,G,X,v); q=2*np.pi*v.ravel()@Mmat(h,G,X)@v.ravel()
    print(typ,q,E+U,E,'%.1e'%mn)
