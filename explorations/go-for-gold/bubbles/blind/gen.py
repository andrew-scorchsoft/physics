import numpy as np
from core import *
from scipy.optimize import minimize
D=np.random.default_rng(7).normal(size=(60,3)); D/=np.linalg.norm(D,axis=1)[:,None]
LS=np.array([[sp(e.reshape(2,4),f.reshape(2,4)) for f in np.eye(8)] for e in np.eye(8)])
def bh(rng,orient=1):
    """T>0. orient: +-1 = sign det of positive-plane block"""
    C=rng.normal(size=(2,2)); 
    if np.linalg.det(C)*orient<0: C=C[:, ::-1]
    L=rng.normal(size=(2,2)); L*=rng.uniform(0,1)**.5/np.linalg.norm(L,2)
    return np.hstack([C,C@L])*np.exp(rng.normal()*.7)
def d6(rng):
    a,b,c=rng.uniform(0,2*np.pi,3); v=np.array([np.cos(c),np.sin(c)])
    return np.outer(v,[np.cos(a),np.sin(a),np.cos(b),np.sin(b)])*np.exp(rng.normal()*.7)
def frames(G,typ): return [np.eye(2) if t=='B' else (np.linalg.svd(g)[0][:,:1]) for g,t in zip(G,typ)]
def affine(G,X):
    L=np.array([LS@g.ravel() for g in G]); rhs=bubble(np.zeros((2,4)),G,X)
    hp=np.linalg.lstsq(L,rhs,rcond=None)[0]; N=np.linalg.svd(L)[2][len(G):]
    return hp,N
def pts(X):
    n=len(X); d=np.linalg.norm(X[:,None]-X[None],axis=-1); s=d[d>0]; r=np.geomspace(s.min()*1e-4,s.max()*300,34)
    P=[(X[:,None,None]+r[None,:,None,None]*D[None,None]).reshape(-1,3)]
    t=1/(1+np.exp(-np.linspace(-7,7,41)))
    for a in range(n):
        for b in range(a+1,n): P.append(X[a]+t[:,None]*(X[b]-X[a]))
    return np.vstack(P)
def minrho(h,G,X,refine=True,which=0,seed=0):
    x=pts(X); f=quant(x,h,G,X)[which]; i=np.argsort(f)[:24]; best=f[i[0]],x[i[0]]
    if not refine: return best
    rng=np.random.default_rng(seed); y=x[i].copy(); fy=f[i].copy()
    s=np.min(np.linalg.norm(y[:,None]-X[None],axis=-1),axis=1)*.3
    for k in range(40):
        z=y[:,None]+s[:,None,None]*rng.normal(size=(24,20,3)); fz=quant(z.reshape(-1,3),h,G,X)[which].reshape(24,20); j=fz.argmin(1); g=fz[range(24),j]
        up=g<fy; y[up]=z[range(24),j][up]; fy[up]=g[up]; s=np.where(up,s*1.2,s*.6)
    for k in np.argsort(fy)[:2]:
        r0=np.min(np.linalg.norm(y[k]-X,axis=1)); o=minimize(lambda q:quant((y[k]+r0*q)[None],h,G,X)[which][0],np.zeros(3),method='BFGS',options=dict(maxiter=30))
        if o.fun<fy[k]: fy[k]=o.fun; y[k]=y[k]+r0*o.x
    k=fy.argmin(); return (fy[k],y[k]) if fy[k]<best[0] else best
def lam(h,G,X,V):
    """min eig of M normalised blockwise: M -> D^-1/2 M D^-1/2 scale free"""
    M=Mmat(h,G,X,V); w=np.linalg.eigvalsh(M); return w[0]/np.abs(w).max()
def sample(rng,n,kind,mode):
    """kind: 'B','D','M'. mode: 'gen','opt' (climb min eig over h), 'scal' (scaling, n>=3)"""
    typ={'B':'B'*n,'D':'D'*n}.get(kind) or ''.join(rng.permutation(list('BD'+''.join(rng.choice(['B','D'],n-2)))))
    for tr in range(400):
        G=np.array([bh(rng,1 if rng.random()<.85 else -1) if t=='B' else d6(rng) for t in typ])
        X=rng.normal(size=(n,3))*np.exp(rng.normal()*.8)
        if mode=='scal':
            # solve sum_b <a,b>/r_ab =0 : n=3 closed form triangle; n=4 numeric
            if n==3:
                k=np.array([sp(G[0],G[1]),sp(G[1],G[2]),sp(G[2],G[0])])
                if not(np.all(k>0)or np.all(k<0)):continue
                a,b,c=abs(k)   # r12,r23,r31
                if a+b<=c or b+c<=a or a+c<=b: continue
                eps=10**rng.uniform(-3,-.5)/a; x3=(a*a+c*c-b*b)/2/a; X=eps*np.array([[0,0,0],[a,0,0],[x3,np.sqrt(c*c-x3*x3),0]])
            else:
                from scipy.optimize import least_squares
                fr=lambda x:np.append(bubble(np.zeros((2,4)),G,x.reshape(4,3)),np.linalg.norm(x)-2)
                o=least_squares(fr,rng.normal(size=12),max_nfev=60)
                if o.cost>1e-16: continue
                X=o.x.reshape(4,3)*10**rng.uniform(-3,-.5)
        hp,N=affine(G,X); V=frames(G,typ)
        z=rng.normal(size=8-n)*np.exp(rng.normal()*1.); h=(hp+z@N).reshape(2,4)
        if mode!='gen' :
            f=lambda z:-lam((hp+z@N).reshape(2,4),G,X,V)
            c=np.linalg.norm(hp)+1; o=minimize(f,z,method='Nelder-Mead',options=dict(maxiter=rng.integers(20,400))); h=(hp+o.x@N).reshape(2,4)
        t=T(h,h)
        if t[0,0]>0 and np.linalg.det(t)>0: return typ,h,G,X
    return None
