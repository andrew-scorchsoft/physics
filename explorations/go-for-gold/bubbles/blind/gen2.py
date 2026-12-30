from gen import *
def mu(x,h,G,X):
    """smallest eigenvalue of T(H,H)+i|w|eps relative to T(h,h)."""
    H=Hx(x,h,G,X); Ci=np.linalg.inv(np.linalg.cholesky(T(h,h))); H=np.einsum('ij,pjm->pim',Ci,H); t=T(H,H)
    w2=(omega(x,G,X)**2).sum(-1)*np.linalg.det(Ci)**2
    s=(t[:,0,0]+t[:,1,1])/2; d=np.sqrt(((t[:,0,0]-t[:,1,1])/2)**2+t[:,0,1]**2+w2)
    det=t[:,0,0]*t[:,1,1]-t[:,0,1]**2-w2
    return np.where(s>0,det/(abs(s)+d),s-d)
def minmu(h,G,X,refine=True,rng=np.random.default_rng(0),rmin=1e-7):
    x=pts(X); f=mu(x,h,G,X); i=np.argsort(f)[:16]; k=i[0]
    if not refine or f[k]<=-1e-3: return f[k],x[k]
    sep=np.linalg.norm(X[:,None]-X[None],axis=-1); sep=sep[sep>0].min()
    y=x[i].copy(); fy=f[i].copy(); s=np.min(np.linalg.norm(y[:,None]-X[None],axis=-1),axis=1)*.3
    for it in range(30):
        z=y[:,None]+s[:,None,None]*rng.normal(size=(16,16,3)); zz=z.reshape(-1,3); fz=mu(zz,h,G,X)
        fz[np.linalg.norm(zz[:,None]-X[None],axis=-1).min(1)<rmin*sep]=9e9
        fz=fz.reshape(16,16); j=fz.argmin(1); g=fz[range(16),j]; up=g<fy; y[up]=z[range(16),j][up]; fy[up]=g[up]; s=np.where(up,s*1.2,s*.6)
    k=fy.argmin(); x0=y[k]; r0=np.linalg.norm(x0-X,axis=1).min()
    if r0>1e-3*sep:
        o=minimize(lambda q:mu((x0+r0*q)[None],h,G,X)[0],np.zeros(3),method='BFGS',options=dict(maxiter=15))
        if o.fun<fy[k]: return o.fun,x0+r0*o.x
    return fy[k],x0
def Mlin(hp,N,G,X,V):
    M0=Mmat(hp.reshape(2,4),G,X,V); return M0,np.array([Mmat((hp+k).reshape(2,4),G,X,V)-M0 for k in N])
def normM(M): 
    # scale-free: divide by diag magnitudes
    w=np.linalg.eigvalsh(M); return w[0]/np.abs(w).max()
def climb(hp,N,G,X,V,z,steps,rng,tonly=False):
    M0,Mi=Mlin(hp,N,G,X,V); sz=[np.linalg.norm(g) for g in G]; q=np.concatenate([[1/np.sqrt(s)]*v.shape[1] for s,v in zip(sz,V)]); Q=np.outer(q,q); M0=M0*Q; Mi=Mi*Q
    def f(z):
        h=(hp+z@N).reshape(2,4); w=np.inf if tonly else np.linalg.eigvalsh(M0+np.tensordot(z,Mi,1))[0]; t=np.linalg.eigvalsh(T(h,h))[0]
        return min(w/ np.linalg.norm(h),t/np.linalg.norm(h)**2*2)
    b=f(z); s=.5*(1+np.linalg.norm(z))
    for k in range(steps):
        zz=z+s*rng.normal(size=len(z))*np.exp(rng.normal()); c=f(zz)
        if c>b: z,b=zz,c; s*=1.3
        else: s*=.93
    return z
def charges(rng,typ): 
    G=[]
    for t in typ:
        g=bh(rng,1 if rng.random()<.9 else -1) if t=='B' else d6(rng)
        if t=='B':
            c=np.linalg.svd(g[:,:2])[1]  # avoid extreme charges
        G.append(g)
    if rng.random()<.4 and 'B' in typ:   # nearly aligned black holes
        g0=bh(rng,1); G=[g if t=='D' else np.exp(.5*rng.normal())*(g0+.4*np.linalg.norm(g0)*np.sqrt(I4(g0))/np.linalg.norm(g0)**2*rng.normal(size=(2,4))) for g,t in zip(G,typ)]
        for i,t in enumerate(typ):
            if t=='B' and not(T(G[i],G[i])[0,0]>0 and I4(G[i])>0): G[i]=g0
    return np.array(G)
def types(rng,n,kind): return {'B':'B'*n,'D':'D'*n}.get(kind) or ''.join(rng.permutation(list('BD'+''.join(rng.choice(['B','D'],n-2)))))
from scipy.optimize import least_squares
def fbub(G):
    k=sp(G[:,None],G[None])
    def f(x):
        y=x.reshape(-1,3); d=np.sqrt(((y[:,None]-y[None])**2).sum(-1))+np.eye(len(y)); return np.append((k/d).sum(1),np.linalg.norm(x)-2)
    return f
def sample2(rng,n,kind,mode):
    typ=types(rng,n,kind)
    for tr in range(600 if mode=="scal" else 60):
        G=charges(rng,typ); X=rng.normal(size=(n,3))*np.exp(rng.normal()*.8+.8)
        if mode=='scal':
            if n==3:
                k=np.array([sp(G[0],G[1]),sp(G[1],G[2]),sp(G[2],G[0])]); a,b,c=abs(k)
                if not(np.all(k>0)or np.all(k<0)) or a+b<=c or b+c<=a or a+c<=b: continue
                x3=(a*a+c*c-b*b)/2/a; X=np.array([[0,0,0],[a,0,0],[x3,np.sqrt(c*c-x3*x3),0]])/a
            else:
                o=least_squares(fbub(G),rng.normal(size=12),max_nfev=40)
                if o.cost>1e-20: continue
                X=o.x.reshape(4,3)
            # perturb shape by O(eps) and scale by eps: h stays O(1)
            e=10**rng.uniform(-4,-.5); X=(X+e*rng.normal(size=X.shape))*e; tonly=True
        hp,N=affine(G,X); V=frames(G,typ); z=rng.normal(size=8-n)*np.exp(rng.normal())
        if mode=='scal':
            z=climb(hp,N,G,X,V,z,60,rng,True); h=(hp+z@N).reshape(2,4)
            if np.linalg.eigvalsh(T(h,h))[0]<=0: continue
        z=z if mode=='scal' and np.linalg.eigvalsh(Mmat((hp+z@N).reshape(2,4),G,X,V))[0]*X.std()<-1e-1*abs(G).max()**2 else climb(hp,N,G,X,V,z,0 if mode=='gen' else int(rng.choice([40,150,300] if mode=="scal" else [5,15,40,150])),rng); h=(hp+z@N).reshape(2,4)
        t=T(h,h)
        if t[0,0]>0 and np.linalg.det(t)>1e-6*np.linalg.norm(h)**4: return typ,h,G,X
