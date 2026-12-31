"""Zero-mode action of k D(-1) on one D3: tensors, bosonic potential, 8 supercharges.
All tensors have Gaussian-integer entries, so random-integer tests are exact in complex128.
Basic (independent) fields: chi[a], a_mu -> Hermitian k x k ; w[ad,i]=w_{adot i}; wb[ad,j]=wbar^{adot j}
 fermions lam[ad,A,i,j]=lambda_{adot A}, th[al,A,i,j]=theta_alpha^A, mu[A,i], mub[A,j].
eh = standard epsilon, eh^{12}=+1.   a_{al ad}=a_mu sigma^mu, sigma=(1,i tau).
"""
import numpy as np
eh=np.array([[0,1],[-1,0]],complex)
tau=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
sig=np.array([np.eye(2)]+[1j*t for t in tau]); sigb=np.array([np.eye(2)]+[-1j*t for t in tau])
def lc(*p):
    s=1
    for i in range(len(p)):
        for j in range(i): s*=np.sign(p[i]-p[j])
    return s
eta=np.zeros((3,4,4)); etab=np.zeros((3,4,4))
for a in range(3):
    for M in range(3):
        for N in range(3): eta[a,M,N]=etab[a,M,N]=lc(a,M,N)
    eta[a,3,a]=1; eta[a,a,3]=-1; etab[a,3,a]=-1; etab[a,a,3]=1
Sig=np.concatenate([eta,1j*etab]).astype(complex)       # (Sigma^a)_{AB}
Sib=np.concatenate([-eta,1j*etab]).astype(complex)      # (Sigmabar^a)^{AB}
for a in range(6):
    for b in range(6):
        assert np.allclose(Sig[a]@Sib[b]+Sig[b]@Sib[a],2*(a==b)*np.eye(4))
comm=lambda x,y:x@y-y@x

class Idx:
    def __init__(s,k):
        s.k=k; n=0; s.off={}
        for nm,sh in [('lam',(2,4,k,k)),('th',(2,4,k,k)),('mu',(4,k)),('mub',(4,k))]:
            sz=int(np.prod(sh)); s.off[nm]=(n,sz,sh); n+=sz
        s.n=n
    def sl(s,nm): o,z,_=s.off[nm]; return slice(o,o+z)

# structure tensors: each fermion bilinear structure as matrix K (psi^T K psi), given bosons
def structures(ix,chi,a,w,wb):
    k=ix.k; I=np.eye(k); a2=np.einsum('mxy,mij->xyij',sig,a); out={}
    def put(n1,n2,T):
        K=np.zeros((ix.n,ix.n),complex); K[ix.sl(n1),ix.sl(n2)]=T.reshape(ix.off[n1][1],ix.off[n2][1]); return K
    # Tr X [chi,Y] with X_ij,Y_kl: X_ij chi_jk Y_ki - X_ij Y_jl chi_li
    ad=lambda c: np.einsum('jk,il->ijkl',c,I)-np.einsum('jk,li->ijkl',I,c)
    adc=np.array([ad(c) for c in chi])
    out['ll']=put('lam','lam',np.einsum('xy,aAB,aijkl->xAijyBkl',eh,Sib,adc))       # eh^{xy} Sib^AB Tr lam_xA[chi,lam_yB]
    out['tt']=put('th','th',np.einsum('xy,aAB,aijkl->xAijyBkl',eh,Sig,adc))         # eh^{al be} Sig_AB Tr th_al^A[chi,th_be^B]
    # Tr [th_al, a_{be ad}] lam_{yd} eh^{al be} eh^{ad yd} = th_ij (a_jk lam_ki - lam_jk a_ki)
    ada=np.einsum('byjk,il->byijkl',a2,I)-np.einsum('jk,byli->byijkl',I,a2)
    out['a']=put('th','lam',np.einsum('xb,yz,AB,byijkl->xAijzBkl',eh,eh,np.eye(4),ada))
    out['m']=put('mub','mu',np.einsum('aAB,aji->AjBi',Sig,chi))                     # mub^A chi mu^B Sig_AB
    out['1']=put('mub','lam',np.einsum('yz,AB,yl,jk->AjzBkl',eh,np.eye(4),w,I))     # mub^{A j} lam_{zA jl} w_{y l} eh^{yz}
    out['2']=put('mu','lam',np.einsum('zk,AB,li->AizBkl',wb,np.eye(4),I))           # wb^{z k} lam_{zA kl} mu^A_l  (order mu lam)
    return out
def anti(K): return K-K.T     # psi^T K psi = 1/2 psi^T (K-K^T) psi

def moment(a,w,wb,sx=1):
    """P^c = W^c + sx * i etabar^c [a,a], i etabar^c_{mn}:=1/2 tau^c_xy (sigbar^{mn});  W^c_ij = wbar^{x j} tau^c_xy w_{y i}"""
    P=[]
    for c in range(3):
        W=np.einsum('xj,xy,yi->ij',wb,tau[c],w)
        E=0
        for m in range(4):
            for n in range(4):
                sb=(sigb[m]@sig[n]-sigb[n]@sig[m])/2
                E=E+0.5*np.trace(tau[c].T@sb)*comm(a[m],a[n])
        P.append(W+sx*E)
    return np.array(P)
def SB(C,chi,a,w,wb,sx=1,v=0):
    S=0
    for x in chi:
        for y in chi: S-=2*C*np.trace(comm(x,y)@comm(x,y))
        for y in a: S-=np.trace(comm(x,y)@comm(x,y))
        S+=np.einsum('xi,ij,xj->',wb,x@x,w)
    P=moment(a,w,wb,sx)
    S+=sum(np.trace(p@p) for p in P)/(16*C)+v/(16*C)*sum(np.trace(p)**2 for p in P)
    return S
def dSB(C,chi,a,w,wb,sx=1,v=0):
    """gradient; returns G with dS=Tr(Gchi dchi)+Tr(Ga da)+Gw_{x}^i dw_xi + ..."""
    k=len(chi[0]); gc=[];
    for x in chi:
        g=0
        for y in chi: g=g-8*C*comm(y,comm(x,y))
        for y in a: g=g-2*comm(y,comm(x,y))
        for s in range(2): g=g+np.outer(x@w[s],wb[s])+np.outer(w[s],wb[s]@x)
        gc.append(g)
    P=moment(a,w,wb,sx); T=(P+v*np.array([np.trace(p)*np.eye(k) for p in P]))/(8*C)
    ga=[]
    for m in range(4):
        g=0
        for y in chi: g=g-2*comm(y,comm(a[m],y))
        for c in range(3):
            for n in range(4):
                sb=(sigb[m]@sig[n]-sigb[n]@sig[m])/2
                # Tr T E, E=e[m,n][am,an]*2 -> variation 2 e Tr T[dam,an]=2e Tr dam [an,T]
                g=g+sx*np.trace(tau[c].T@sb)*comm(a[n],T[c])
        ga.append(g)
    cc=np.einsum('aij,ajk->ik',chi,chi)
    gw=np.einsum('xi,ij->xj',wb,cc)+np.einsum('xj,cxy,cji->yi',wb,tau,T)
    gb=np.einsum('ij,xj->xi',cc,w)+np.einsum('cxy,yi,cji->xj',tau,w,T)
    return np.array(gc),np.array(ga),gw,gb

def variations(ix,r):
    """delta boson = xi_{e} psi_I * R : returns arrays R[xi(2,4 flat), boson idx, I]; xi=xi_{adot A}"""
    k=ix.k; I=np.eye(k); D={}
    def full(nm,T,nb):
        X=np.zeros((8,nb,ix.n),complex); X[:,:,ix.sl(nm)]=T.reshape(8,nb,ix.off[nm][1]); return X
    I4=np.eye(4);I2=np.eye(2)
    D['chi']=r['chi']*full('lam',np.einsum('aAB,xy,ik,jl->xAaijyBkl',Sib,eh,I,I),6*k*k)
    # da_{al ad}=xi_{ad A} th_al^A ; a_mu=1/2 tr(sigb_mu a)
    D['a']=r['a']*full('th',np.einsum('mxb,AB,ik,jl->xAmijbBkl',sigb/2,I4,I,I),4*k*k)
    D['w']=r['w']*full('mu',np.einsum('xy,AB,ij->xAyiBj',I2,I4,I),2*k)
    D['wb']=r['wb']*full('mub',np.einsum('yx,AB,ij->xAyiBj',eh,I4,I),2*k)
    return D
def dfermi(ix,f,C,chi,a,w,wb,sx=1,v=0,shift=None):
    """delta psi_I = F[xi, I] xi"""
    k=ix.k; I4=np.eye(4); F=np.zeros((8,ix.n),complex)
    a2=np.einsum('mxy,mij->xyij',sig,a)
    cc=np.zeros((4,4,k,k),complex)
    for p in range(6):
        for q in range(6): cc+=np.einsum('AB,ij->ABij',Sig[p]@Sib[q],comm(chi[p],chi[q]))
    P=moment(a,w,wb,sx); 
    P=P+v*np.array([np.trace(p)*np.eye(k) for p in P])
    if shift is not None: P=P+np.array([s*np.eye(k) for s in shift])
    # dlam_{yB}= f1 cc_B^A xi_{yA} + f2/(C) P^c (tau^c)_{?} xi ; index: tau^c_x^y pairs wbar^x w_y so acts xi_y -> (tau^c)^T-type
    X=f['1']*np.einsum('BAij,xy->xAyBij',cc,np.eye(2))+f['2']/C*np.einsum('cij,cyx,AB->xAyBij',P,tau,I4)
    F[:,ix.sl('lam')]=X.reshape(8,-1)
    F[:,ix.sl('th')]=f['3']*np.einsum('aBA,yx,abyij->xAbBij',Sib,eh,np.array([[[comm(c,a2[b,y]) for y in range(2)] for b in range(2)] for c in chi])).reshape(8,-1)
    F[:,ix.sl('mu')]=f['4']*np.einsum('aBA,yx,aij,yj->xABi',Sib,eh,chi,w).reshape(8,-1)
    F[:,ix.sl('mub')]=f['5']*np.einsum('aBA,xj,aji->xABi',Sib,wb,chi).reshape(8,-1)
    return F
def rnd(k,rng,hi=3):
    g=lambda s:rng.integers(-hi,hi+1,s)+1j*rng.integers(-hi,hi+1,s)
    def H(n):
        x=np.triu(np.ones((k,k)),1)*g((n,k,k)); return x+np.conj(np.transpose(x,(0,2,1)))+np.einsum('ni,ij->nij',rng.integers(-hi,hi+1,(n,k)),np.eye(k))
    chi=H(6);a=H(4);w=g((2,k)).astype(complex); return chi,a,w,w.conj()
def linear_terms(ix,c,f,r,C,B,sx=1,v=0,shift=None,Smod=None):
    """coefficient of xi psi_I in delta S (sign: xi psi ordering). delta S_F = 1/2(dpsi^T A psi + psi^T A dpsi)= dpsi^T A psi"""
    K=structures(ix,*B); A=sum(c[n]*anti(K[n]) for n in K)
    F=dfermi(ix,f,C,*B,sx=sx,v=v,shift=shift); D=variations(ix,r)
    gc,ga,gw,gb=dSB(C,*B,sx=sx,v=v)
    t=lambda g:np.transpose(g,(0,2,1)).reshape(-1)
    L=np.einsum('i,xiI->xI',t(gc),D['chi'])+np.einsum('i,xiI->xI',t(ga),D['a'])+np.einsum('i,xiI->xI',gw.reshape(-1),D['w'])+np.einsum('i,xiI->xI',gb.reshape(-1),D['wb'])
    return L, F@A
def cubic(ix,c,r,xi=None):
    """max |coefficient| of xi psi psi psi in delta_boson S_F (totally antisymmetrised)."""
    k=ix.k; D=variations(ix,r); n=ix.n; z=[np.zeros((6,k,k),complex),np.zeros((4,k,k),complex),np.zeros((2,k),complex),np.zeros((2,k),complex)]
    T=np.zeros((8,n,n,n),complex) if xi is None else np.zeros((n,n,n),complex)
    for b,nm in enumerate(['chi','a','w','wb']):
        for i in range(z[b].size):
            z[b].flat[i]=1; K=structures(ix,*z); z[b].flat[i]=0
            A=sum(c[q]*anti(K[q]) for q in K)/2; d=D[nm][:,i,:]
            if xi is None: T+=np.einsum('xI,JK->xIJK',d,A)
            else: 
                dd=d[xi]; nz=np.nonzero(dd)[0]
                for I in nz: T[I]+=dd[I]*A
    if xi is None: return np.abs(T+np.transpose(T,(0,2,3,1))+np.transpose(T,(0,3,1,2))).max(), None
    X=T+np.transpose(T,(1,2,0))+np.transpose(T,(2,0,1)); return np.abs(X).max(),np.abs(T).max()
def rref(N,tol=1e-9):
    R=np.array(N,complex); R/=np.abs(R).max(axis=1,keepdims=True); p=0
    for j in range(R.shape[1]):
        if p==len(R): break
        i=p+np.argmax(np.abs(R[p:,j]))
        if abs(R[i,j])<tol: R[p:,j]=0; continue
        R[[p,i]]=R[[i,p]]; R[p]/=R[p,j]
        for q in range(len(R)):
            if q!=p: R[q]-=R[q,j]*R[p]
        p+=1
    return R
