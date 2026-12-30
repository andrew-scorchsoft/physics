"""Linearised 11D sugra on AdS5 x SU(3)/T, spin-0 modes in the adjoint. Numeric build (numpy).
Fields are T-equivariant functions G -> V^{(x)k}; f(g)=<v,rho(g)w>, so e_m f <-> rho(T_m) w."""
import numpy as np, itertools
from fractions import Fraction
# --- su(3) basis: lambda^{1,2}: (12); {4,3}: (13)... just use E_ij-E_ji, i(E_ij+E_ji)
def E(i,j):
    m=np.zeros((3,3),complex); m[i,j]=1; return m
pairs=[(0,1),(1,2),(2,0)]
T=[]
for (i,j) in pairs: T+= [E(i,j)-E(j,i), 1j*(E(i,j)+E(j,i))]
T+= [1j*(E(0,0)-E(1,1)), 1j*(E(1,1)-E(2,2))]
B=np.array([t.flatten() for t in T]).T
Binv=np.linalg.pinv(np.vstack([B.real,B.imag]))
def coords(X):
    v=X.flatten(); return np.rint(Binv@np.concatenate([v.real,v.imag])*4)/4
f=np.zeros((8,8,8))   # [T_i,T_j]=f[k,i,j]T_k
for i in range(8):
    for j in range(8): f[:,i,j]=coords(T[i]@T[j]-T[j]@T[i])
ad=np.array([f[:,i,:] for i in range(8)])   # rho(T_i) on the 8: ad[i][k,j]=f[k,i,j]
eta=np.eye(8); eta[6,7]=eta[7,6]=-.5   # -tr/2 on su(3): rho(T) is skew for this
def geom(a):
    g=np.repeat(np.array(a,float),2); 
    fh=f[:6,:6,:6]
    fl=np.einsum('kij,k->kij',fh,g)   # g_kk f^k_ij
    # 2 g(D_i e_j, e_k)= g([i,j],k) - g([j,k],i) + g([k,i],j)
    G=0.5*(np.einsum('kij->ijk',fl)-np.einsum('ijk->ijk',fl)+np.einsum('jki->ijk',fl))
    Gam=np.einsum('ijk,k->kij',G,1/g)  # Gam[k,i,j]: D_i e_j = Gam^k_ij e_k
    return g,Gam
def cov(t,Gam,rep=True):
    """t: array [idx...(6), 8]; returns D_m t with m first (lower indices)."""
    r=t.ndim-1
    out=np.einsum('mkj,...j->m...k',ad[:6],t) if rep else np.zeros((6,)+t.shape)
    for s in range(r):
        # - Gam^k_{m n_s} t_{..k..}
        x=np.tensordot(Gam,t,axes=(0,s)) # [m,n_s,rest]
        x=np.moveaxis(x,1,1+s)
        out=out-x
    return out
def background(a,beta):
    """beta_i with sum 0: *F=sum beta_i j_i, j_i = sigma_i lam^{2i-1,2i}. returns F_{mnpq} lower"""
    g=np.repeat(np.array(a,float),2)
    # orthonormal comps x_i=beta_i/a_i ; F orthonormal on complement planes
    x=np.array(beta)/np.array(a)
    F=np.zeros((6,)*4)
    pl=[(0,1),(2,3),(4,5)]
    for i in range(3):
        j,k=[q for q in range(3) if q!=i]
        idx=pl[j]+pl[k]
        val=x[i]*a[j]*a[k]
        for p in itertools.permutations(range(4)):
            s=np.linalg.det(np.eye(4)[list(p)])
            F[tuple(idx[q] for q in p)]=round(s)*val
    return F
def ricci_bg(a):
    g,Gam=geom(a)
    # R(X,Y)Z on reductive homogeneous space
    fh=f[:6,:6,:6]
    A=np.moveaxis(Gam,1,0) # A[i][k,j]
    R=np.zeros((6,)*4)
    for i in range(6):
        for j in range(6):
            M=A[i]@A[j]-A[j]@A[i]-np.einsum('k,kab->ab',fh[:,i,j],A)-np.einsum('k,kab->ab',f[6:,i,j],ad[6:,:6,:6])
            R[:,:,i,j]=M
    return np.einsum('kjki->ij',R)
# ---- T-invariant tensors with values in the 8
def Tinv(rank,sym):
    """basis of T-invariant [idx,8] arrays; sym: 'gen','sym','alt'"""
    if rank==0: base=[np.array(1.)]
    else:
        base=[]
        for c in (itertools.combinations(range(6),rank) if sym=='alt' else itertools.combinations_with_replacement(range(6),rank)):
            t=np.zeros((6,)*rank)
            for p in itertools.permutations(range(rank)):
                s=round(np.linalg.det(np.eye(rank)[list(p)])) if sym=='alt' else 1
                t[tuple(c[q] for q in p)]=s
            base.append(t)
    vecs=[]
    for t in base:
        for k in range(8):
            v=np.zeros(8);v[k]=1; vecs.append(np.multiply.outer(t,v))
    rows=[]
    for al in (6,7):
        col=[]
        for w in vecs:
            o=np.einsum('kj,...j->...k',ad[al],w)
            # lower index s: component along f: e_al acts; equivariance: rho(T_al)w_n - f^k_{al n} w_k=0
            for s in range(rank):
                x=np.tensordot(ad[al][:6,:6],w,axes=(0,s)); o=o-np.moveaxis(x,0,s)
            col.append(o.flatten())
        rows.append(np.array(col).T)
    M=np.vstack(rows)
    u,s,vh=np.linalg.svd(M); n=(s>1e-9).sum()
    N=vh[n:].T
    N=np.array(rref(N.T))
    return [sum(c*w for c,w in zip(r,vecs)) for r in N]
def rref(A):
    A=A.copy();r=0
    for c in range(A.shape[1]):
        if r==A.shape[0]:break
        p=r+np.argmax(abs(A[r:,c]))
        if abs(A[p,c])<1e-9: continue
        A[[r,p]]=A[[p,r]];A[r]/=A[r,c]
        for i in range(A.shape[0]):
            if i!=r:A[i]-=A[i,c]*A[r]
        r+=1
    A=np.rint(A*12)/12
    return A
S0=Tinv(0,'gen');S1=Tinv(1,'alt');S2=Tinv(2,'alt');S3=Tinv(3,'alt');SH=Tinv(2,'sym')
def alt4(D):
    """(da)_{mnpq} = D_m a_npq - D_n a_mpq + D_p a_mnq - D_q a_mnp; D[m,n,p,q,.]"""
    return D-np.einsum('nmpq...->mnpq...',D)+np.einsum('pmnq...->mnpq...',D)-np.einsum('qmnp...->mnpq...',D)
def apply_M(H,A,a,F,g,Gam):
    gi=1/g
    trH=np.einsum('mm...,m->...',H,gi); phi=-trH/3; h=5*phi+trH
    # delta R_mn (without box5)
    DH=cov(H,Gam)            # D_p H_mn
    DDH=cov(DH,Gam)          # D_q D_p H_mn
    lap=np.einsum('ppmn...,p->mn...',DDH,gi)
    t1=np.einsum('pmnp...,p->mn...',DDH,gi)     # D^p D_m H_np
    Ddh=cov(cov(h,Gam),Gam)     # [m,n]
    dR=0.5*(t1+np.swapaxes(t1,0,1)-lap-Ddh)
    # flux
    f4=alt4(cov(A,Gam))
    gg=lambda X:np.einsum('mpqr...,p,q,r->mpqr...',X,gi,gi,gi)
    Fu3=gg(F)
    FF=np.einsum('mpqr,npqr->mn',F,Fu3)
    S=np.einsum('mm,m->',FF,gi)
    d1=np.einsum('mpqr...,npqr->mn...',f4,Fu3); d1=d1+np.swapaxes(d1,0,1)
    # variation of inverse metric: -3 F_mpqr F_n^{p'qr} H^{pp'}
    Hu=np.einsum('mn...,m,n->mn...',H,gi,gi)
    d2=-3*np.einsum('mpqr,nsqr,q,r,ps...->mn...',F,F,gi,gi,Hu)
    dS=2*np.einsum('mpqr...,mpqr,m->...',f4,Fu3,gi)-4*np.einsum('mn,mn...->...',FF,Hu)
    G=np.diag(g)
    dT=(d1+d2)/12-(H*S+np.multiply.outer(G,dS))/144
    ME=2*(dR-dT)       # box5 H = ME
    # Ricci is delta R_mn = -1/2 box5 H + dR
    # Maxwell: box5 a_npq + D^m[ f_mnpq + h/2 F_mnpq - H_m^k F_knpq - H_n^k F_mkpq - ...]=0  (indices lowered)
    X=f4+0.5*np.multiply.outer(F,h)
    Hm=np.einsum('mk...,k->mk...',H,gi)
    y=np.einsum('mk...,knpq->mnpq...',Hm,F)
    X=X-y+np.einsum('nmpq...->mnpq...',y)-np.einsum('pmnq...->mnpq...',y)+np.einsum('qmnp...->mnpq...',y)
    DX=cov(X,Gam)
    MA=-np.einsum('mmnpq...,m->npq...',DX,gi)
    # constraints
    C1=np.einsum('mnm...,m->n...',np.swapaxes(DH,1,1),gi)+cov(trH,Gam)/3
    C1=np.einsum('mmn...,m->n...',DH,gi)+cov(trH,Gam)/3
    # mu m Einstein: 1/2 d_mu C1_m = 1/12 * d_mu a_npq F_m^npq
    C1=C1-np.einsum('mnpq,npq...->m...',Fu3,A)/6
    C2=np.einsum('mmnp...,m->np...',cov(A,Gam),gi)
    return ME,MA,C1,C2
def flat(H,A): return np.concatenate([H.flatten(),A.flatten()])
def build(a,beta):
    g,Gam=geom(a);F=background(a,beta)
    basis=[(H,np.zeros((6,6,6,8))) for H in SH]+[(np.zeros((6,6,8)),A) for A in S3]
    Bm=np.array([flat(*b) for b in basis]).T
    Bp=np.linalg.pinv(Bm)
    cols=[];Cs=[];K=np.zeros((len(basis),)*2)
    for b in basis:
        ME,MA,C1,C2=apply_M(b[0],b[1],a,F,g,Gam)
        v=flat(ME,MA);c=Bp@v
        assert np.allclose(Bm@c,v)
        cols.append(c);Cs.append(np.concatenate([C1.flatten(),C2.flatten()]))
    gi=1/g
    for i,b in enumerate(basis):
        for j,d in enumerate(basis):
            t1=np.einsum('mm...,m->...',b[0],gi);t2=np.einsum('mm...,m->...',d[0],gi)
            K[i,j]=0.25*(np.einsum('mnx,mny,m,n,xy->',b[0],d[0],gi,gi,eta)+t1@eta@t2/3)+np.einsum('npqx,npqy,n,p,q,xy->',b[1],d[1],gi,gi,gi,eta)/12
    return np.array(cols).T,np.array(Cs).T,K
def fluxes(a):
    a=np.array(a,float)
    u=np.array([a[i]**2*(-5*a[i]**2+a[j]**2+a[k]**2+12*a[i]*(a[j]+a[k])-6*a[j]*a[k])*2/(3*a.prod()) for i,j,k in ((0,1,2),(1,2,0),(2,0,1))])
    r=np.sqrt(np.maximum(u,0)); i=np.argmax(r); r=-r; r[i]=-r[i]
    return r
def roots(m):
    y=(m*m-4*m+103)/(3*(m*m+128)); z=(m-14)*(7*m*m-88*m+346)/(162*(m-8)*(m*m+128))
    return np.sort(np.roots([1,-1,y,-z]).real)
def spectrum(a,beta):
    M,C,K=build(a,beta)
    S=((np.array(beta)/np.array(a))**2).sum(); L2=24/S
    u,s,vh=np.linalg.svd(C);n=(s>1e-8).sum();N=vh[n:].T
    # M preserves ker C?
    inv=np.abs(C@M@N).max()
    KM=K@M; sy=0
    Kr=N.T@K@N;Vr=N.T@KM@N
    import scipy.linalg as sl
    sy=np.abs(Vr-Vr.T).max()/np.abs(Vr).max();w=sl.eigh((Vr+Vr.T)/2,Kr)[0]*L2
    return w,inv,sy,n,L2
if __name__=="__main__":
    np.set_printoptions(precision=8,suppress=True,linewidth=140)
    print([len(x) for x in (S0,S1,S2,S3,SH)])
    a=[.3,.5,.9];print(np.diag(ricci_bg(a)),[(a[i]**2-a[j]**2-a[k]**2+6*a[j]*a[k])/np.prod(a) for i,j,k in ((0,1,2),(1,2,0),(2,0,1))])
    for m in (68,2,3.,5,6.8644712,40,29.13552873):
        a=roots(m);b=fluxes(a);w,inv,sy,n,L2=spectrum(a,b)
        print(m,a/a[0],b.sum(),'inv %.1e sym %.1e rank %d'%(inv,sy,n));print(w)
