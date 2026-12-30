import numpy as np
eta=np.diag([1.,1.,-1.,-1.])
# charge = 2x4 array X[i]; T(X,Y)=X eta Y^T ; I4=det T(X,X); <X,Y>=T12-T21
T=lambda X,Y: np.einsum('...im,m,...jm->...ij',X,np.diag(eta),Y)
def sp(X,Y):
    t=T(X,Y); return t[...,0,1]-t[...,1,0]
I4=lambda X: np.linalg.det(T(X,X))
def Hx(x,h,G,X):
    r=np.linalg.norm(x[:,None]-X[None],axis=-1); return h+np.einsum('pa,aim->pim',1/r,G)
def omega(x,G,X):
    """*domega=<dH,H>, uses bubble eqs. Closed form: -2 sum_{a<b}<a,b> ya x yb/(ra rb R(ra+rb+R)) * sgn, sgn fixed in test"""
    y=x[:,None]-X[None]; r=np.linalg.norm(y,axis=-1); w=np.zeros_like(x)
    for a in range(len(G)):
        for b in range(a+1,len(G)):
            R=np.linalg.norm(X[a]-X[b])
            w-=2*sp(G[a],G[b])*np.cross(y[:,a],y[:,b])/(r[:,a]*r[:,b]*R*(r[:,a]+r[:,b]+R))[:,None]
    return w
def bubble(h,G,X):
    n=len(G); return np.array([sum(sp(G[a],G[b])/np.linalg.norm(X[a]-X[b]) for b in range(n) if b!=a)-sp(h,G[a]) for a in range(n)])
def Mmat(h,G,X,V=None):
    """full 2n x 2n; V: list per centre of orthonormal 2xk frames (k=1 for D6) -> reduced matrix"""
    n=len(G); M=np.zeros((n,2,n,2))
    for a in range(n):
        Ha=h.copy()
        for b in range(n):
            if b!=a:
                R=np.linalg.norm(X[a]-X[b]); Ha=Ha+G[b]/R; M[a,:,b,:]=-2*T(G[a],G[b])/R
        M[a,:,a,:]=2*T(G[a],Ha)
    M=M.reshape(2*n,2*n)
    if V is None: return M
    B=np.zeros((2*n,sum(v.shape[1] for v in V))); c=0
    for a,v in enumerate(V): B[2*a:2*a+2,c:c+v.shape[1]]=v; c+=v.shape[1]
    return B.T@M@B
def quant(x,h,G,X):
    """rho=lmin/(|lmin|+|lmax|) of T+i|w|eps ; also I4-w^2"""
    H=Hx(x,h,G,X); t=T(H,H); w2=(omega(x,G,X)**2).sum(-1)
    s=(t[:,0,0]+t[:,1,1])/2; d=np.sqrt(((t[:,0,0]-t[:,1,1])/2)**2+t[:,0,1]**2+w2)
    return (s-d)/(abs(s)+d), t[:,0,0]*t[:,1,1]-t[:,0,1]**2-w2
