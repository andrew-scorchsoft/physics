"""Scout B, Q0182. Scalar Kaluza-Klein masses of AdS5 x M6 with internal four-form flux in 11D supergravity, M6=G/H.

Metric and three-form fluctuations h_mn, c_mnp on G/H are finite matrices, one SU(3) (or other G) representation at a time.
Gauge: h_mu m = 0, C_mu mn = 0, h_munu = -(1/3) g_munu h^m_m. Constraints kept:
  div(h)_m + (1/3) d_m tr h = (1/6) c^npq G_mnpq   and   div c = 0.
The mass operator must map the constraint surface to itself; scalars() returns the failure of that as its second output.
Masses are m^2 L^2, so the Breitenlohner-Freedman (BF) bound is -4. One agent, one method, unrefereed.
"""
import numpy as np, itertools, sys
# ---------- su(3) with paper's structure constants ----------
f=np.zeros((9,9,9))
def setf(i,j,k,v):  # f^i_{jk} cyclic + antisym
    for a,b,c in [(i,j,k),(j,k,i),(k,i,j)]:
        f[a,b,c]=v; f[a,c,b]=-v
for i,j,k in [(1,5,4),(1,3,6),(2,4,6),(2,3,5),(3,4,7),(5,7,6)]: setf(i,j,k,1.)
setf(1,2,7,2.); setf(3,4,8,np.sqrt(3)); setf(5,6,8,np.sqrt(3))
f=f[1:,1:,1:]  # f[K,I,J]
J=np.einsum('mij,lmk->lijk',f,f); jac=J+J.transpose(0,2,3,1)+J.transpose(0,3,1,2)
assert abs(jac).max()<1e-12,abs(jac).max()
def adj(): return np.array([f[:,I,:] for I in range(8)],dtype=complex)  # (T_I)^K_J=f^K_{IJ}
# fundamental: find 3x3 antiherm rep by diagonalising: build from adjoint via roots -> solve using standard Gell-Mann map
def fundamental():
    l=np.zeros((9,3,3),complex)
    l[1][0,1]=l[1][1,0]=1; l[2][0,1]=-1j; l[2][1,0]=1j; l[3]=np.diag([1,-1,0])
    l[4][0,2]=l[4][2,0]=1; l[5][0,2]=-1j; l[5][2,0]=1j
    l[6][1,2]=l[6][2,1]=1; l[7][1,2]=-1j; l[7][2,1]=1j; l[8]=np.diag([1,1,-2])/np.sqrt(3)
    GM=l[1:]
    # search signed assignment: 1,2 ->(l1,l2); 3,4 & 5,6 -> (l4,l5),(l6,l7) with signs/swaps ; 7->l3 ; 8->l8
    for swap in (0,1):
      A,B=((4,5),(6,7)) if not swap else ((6,7),(4,5))
      for o in itertools.product((0,1),repeat=3):
        for sg in itertools.product((1,-1),repeat=8):
          p=[(1,2),A,B]; p=[q if not oo else q[::-1] for q,oo in zip(p,o)]
          idx=[p[0][0],p[0][1],p[1][0],p[1][1],p[2][0],p[2][1],3,8]
          T=np.array([-1j*s*l[i] for s,i in zip(sg,idx)])
          com=np.einsum('iab,jbc->ijac',T,T); com=com-com.transpose(1,0,2,3)
          if abs(com-np.einsum('kij,kab->ijab',f,T)).max()<1e-10: return T
    raise Exception('no rep')
F3=fundamental()
def irrep(p,q):
    """highest component of Sym^p(3) x Sym^q(3bar), via Casimir projector"""
    def sym(T,n):
        d=3; st=[s for s in itertools.product(range(n+1),repeat=3) if sum(s)==n]; ix={s:i for i,s in enumerate(st)}
        R=np.zeros((8,len(st),len(st)),complex)
        for s,i in ix.items():
            for b in range(3):
                if s[b]==0: continue
                for a in range(3):
                    t=list(s); t[b]-=1; t[a]+=1
                    amp=np.sqrt(s[b]*(t[a])) if a!=b else s[b]
                    R[:,ix[tuple(t)],i]+=T[:,a,b]*amp
        return R
    A=sym(F3,p); B=sym(F3.conj(),q); da,db=A.shape[1],B.shape[1]
    R=np.array([np.kron(A[i],np.eye(db))+np.kron(np.eye(da),B[i]) for i in range(8)])
    C=-np.einsum('iab,ibc->ac',R,R); w,v=np.linalg.eigh(C)
    top=w[-1]; V=v[:,w>top-1e-6]; assert V.shape[1]==(p+1)*(q+1)*(p+q+2)//2,(V.shape,p,q)
    r=np.array([V.conj().T@R[i]@V for i in range(8)])
    return r,top
class Geo:
    def __init__(s,al2):
        a=np.sqrt(np.array([al2[0]]*2+[al2[1]]*2+[al2[2]]*2)); s.a=a
        fc=f[:6,:6,:6]  # f^c_{ab}
        C=np.einsum('cab,c,a,b->abc',fc,a,1/a,1/a)  # C[a,b,c]: [e_a,e_b]=C_ab^c e_c
        # Gam[a,b,c]=<D_a e_b,e_c> = 1/2(C_ab^c - C_bc^a + C_ca^b)
        s.Gam=.5*(C-np.einsum('bca->abc',C)+np.einsum('cab->abc',C)); s.C=C
def antisym_basis(k):
    out=[]
    for c in itertools.combinations(range(6),k):
        t=np.zeros((6,)*k)
        for p in itertools.permutations(range(k)):
            sg=np.linalg.det(np.eye(k)[list(p)]); t[tuple(c[i] for i in p)]=sg
        out.append(t/np.sqrt(np.prod(range(1,k+1))))
    return np.array(out)
def sym_basis():
    out=[]
    for i in range(6):
        for j in range(i,6):
            t=np.zeros((6,6)); t[i,j]=t[j,i]=1; out.append(t/np.linalg.norm(t))
    return np.array(out)

# ---------- operator algebra and the fluctuation operator ----------
I6=np.eye(6)
class Op:
    """sum_ab R_a R_b Q[a,b] + R_a P[a] + Z ; matrices m x n"""
    def __init__(s,Z,P=None,Q=None): s.Z,s.P,s.Q=Z,P,Q
    def __matmul__(s,o):
        Z=s.Z@o.Z; P=0; Q=None
        if s.P is not None: P=P+s.P@o.Z
        if o.P is not None: P=P+s.Z@o.P
        if s.P is not None and o.P is not None: Q=np.einsum('amk,bkn->abmn',s.P,o.P,optimize=True)
        if s.Q is not None: assert o.P is None; Q=(0 if Q is None else Q)+s.Q@o.Z
        if o.Q is not None: assert s.P is None; Q=(0 if Q is None else Q)+s.Z@o.Q
        return Op(Z,None if isinstance(P,int) else P,Q)
    def __add__(s,o):
        def ad(x,y): return y if x is None else x if y is None else x+y
        return Op(s.Z+o.Z,ad(s.P,o.P),ad(s.Q,o.Q))
    def __rmul__(s,c): return Op(c*s.Z,None if s.P is None else c*s.P,None if s.Q is None else c*s.Q)
    def on(s,R,Nout,Nin):
        # N: [V,n,N]
        x=np.tensordot(Nin,s.Z,axes=([1],[1])).transpose(0,2,1)
        def dag(x): return np.tensordot(Nout.conj(),x,axes=([0,1],[0,1])) if Nout is not None else x
        if s.P is not None:
            for a in range(6): x=x+np.einsum('vw,wmN->vmN',R[a],np.tensordot(Nin,s.P[a],axes=([1],[1])).transpose(0,2,1),optimize=True)
        if s.Q is not None:
            RN=[np.tensordot(R[b],Nin,axes=([1],[0])) for b in range(6)]
            for a in range(6):
                y=0
                for b in range(6): y=y+np.tensordot(RN[b],s.Q[a,b],axes=([1],[1])).transpose(0,2,1)
                x=x+np.tensordot(R[a],y,axes=([1],[0]))
        return dag(x)
def alg(L): return Op(np.asarray(L))
def mat(fun,Bin,Bout):  # algebraic linear map on tensors in bases
    return np.array([np.tensordot(Bout,fun(b),axes=(list(range(1,Bout.ndim)),list(range(Bout.ndim-1)))) for b in Bin]).T
def fullbasis(k): return np.eye(6**k).reshape((6**k,)+(6,)*k)
class Sys:
    def __init__(s,al2,fl):
        """al2 = alpha_i^2; fl=(g1,g2,g3) frame comps so that G=*(sum g_i j_i)  """
        s.geo=Geo(al2); a=s.geo.a; Gam=s.geo.Gam; s.al2=np.array(al2,float)
        def nab(k,Bin=None):
            """nabla on rank k full tensors -> rank k+1 full; Op"""
            n=6**k; Z=np.zeros((6,n,n)); B=fullbasis(k)
            for r in range(k):
                t=np.tensordot(B,Gam,axes=([1+r],[2])) # B idx rest..., a,b ; psi_c Gam[a,b,c]
                t=np.moveaxis(t,-1,1+r) # rest with b in place, last = a
                Z-=np.moveaxis(t,-1,0).reshape(6,n,n).transpose(0,2,1)
            P=np.zeros((6,6*n,n))
            for c in range(6): P[c,c*n:(c+1)*n,:]=np.eye(n)/a[c]
            return Op(Z.reshape(6*n,n),P)
        S=sym_basis(); A={k:antisym_basis(k) for k in range(0+1,7)}; s.S,s.A=S,A
        fl_=lambda B:B.reshape(B.shape[0],-1)
        ES=alg(fl_(S).T); E={k:alg(fl_(A[k]).T) for k in A}   # embed basis->full
        PS=alg(fl_(S)); Pk={k:alg(fl_(A[k])) for k in A}
        s.nab=nab
        eps=A[6][0]*np.sqrt(720)
        j=np.zeros((3,6,6)); # frame two-forms unit: j1=e12, j2=-e34, j3=e56
        j[0][0,1]=1;j[0][1,0]=-1;j[1][2,3]=-1;j[1][3,2]=1;j[2][4,5]=1;j[2][5,4]=-1
        om=sum(g*x for g,x in zip(fl,j)); G=.5*np.einsum('ab,abcdef->cdef',om,eps); s.G=G; s.om=om
        # exterior derivative / divergence on components (projected bases)
        n1,n2,n3=nab(1),nab(2),nab(3)
        s.n1,s.n2,s.n3=n1,n2,n3
        def d_(k,n): return (k+1.)*(Pk[k+1]@(n@E[k]))   # (d w)_{a..}= (k+1) antisym(nabla w)
        s.d1=d_(1,n1); s.d2=d_(2,n2); s.d3=d_(3,n3)
        # divergences, tensor normalisation: basis has unit full-contraction norm for all k: adjoint: <dw,x>_full...
        def tr12(k): # contraction of first two indices, full rank k+2 -> rank k
            return np.kron(np.eye(6).reshape(1,36),np.eye(6**k))
        # divergence of k-form: nabla^m w_{m...}
        def div(k,n): return Pk[k-1]@(alg(tr12(k-1))@(n@E[k])) if k>1 else alg(tr12(0))@(n@E[k])
        s.div2=div(2,n2); s.div3=div(3,n3)
        # div on 4-form via adjointness: <w,div X>_full = -<nabla w, X>_full = -(1)<antisym nabla w,X> = -1/4 <d w,X>
        s.div4=s.adj(-.25*s.d3)
        s.divS=alg(tr12(1))@(n2@ES)            # nabla^m t_mn, vector
        # second derivatives of t
        N1=n1; n2S=n2@ES
        perm=np.eye(216).reshape(216,6,6,6)
        # nabla^p nabla_m t_pn : T_{m p n}=nabla_m t_pn ; reorder to p first: X_{p m n}=T_{m p n}; divergence over first index of rank 3 tensor nabla_a X_{p m n}, a=p
        sw=alg(perm.transpose(0,2,1,3).reshape(216,216).T)
        c3=alg(tr12(2))
        # avoid building 1296x216 dense nabla? it's fine
        X=c3@(n3@(sw@n2S)); X=PS@X   # symmetrised projection
        box=PS@(c3@(n3@n2S))
        trv=np.array([np.trace(b) for b in S])[None,:]
        s.tr=alg(trv)
        n0=nab(0); s.n0=n0
        hess=PS@(n1@n0); s.hess=hess
        G2=np.sum(G*G)
        dc_S=mat(lambda b:(1/12.)*(lambda y:y+y.T)(np.einsum('mpqr,npqr->mn',b,G))-(1/72.)*I6*np.sum(G*b),A[4],S)
        GG=np.einsum('mpqr,nPqr->mnpP',G,G); g3=np.einsum('pqrs,Pqrs->pP',G,G)
        tS=mat(lambda t:-.25*np.einsum('mnpP,pP->mn',GG,t)-(1/144.)*(t*G2-4*I6*np.sum(g3*t)),S,S)
        Mtt=2.*X+(-1.)*box+(2/3.)*(hess@s.tr)+(-2.)*alg(tS)
        Mtc=(-2.)*(alg(dc_S)@s.d3)
        def tG(t):
            y=np.einsum('mr,rnpq->mnpq',t,G); 
            return y-y.transpose(1,0,2,3)-y.transpose(2,1,0,3)-y.transpose(3,1,2,0) 
        KG=mat(lambda t:-(np.trace(t)/3)*G-tG(t),S,A[4])
        Mcc=(-1.)*(s.div4@s.d3); Mct=(-1.)*(s.div4@alg(KG))
        s.M=(Mtt,Mtc,Mct,Mcc)
        # constraints
        cG=mat(lambda b:-(1/6.)*np.einsum('npq,mnpq->m',b,G),A[3],np.eye(6))
        s.con_t=s.divS+(1/3.)*(n0@s.tr); s.con_c=alg(cG); s.con_c2=s.div3
        s.G2=G2
        # external trace eq check: m^2 a + box a = (1/72)(a G2 + dG2), a=-t/3
        s.L2=4/(G2/144.)   # R_munu=-4/L^2 g = -G2/144 g
    def adj(s,o):
        # adjoint: (R_a P_a)^dagger = -R_a P_a^T (R antihermitian)
        return Op(o.Z.T,None if o.P is None else -o.P.transpose(0,2,1))
    def ricci(s):
        # from commutator on vectors
        n1,n2=s.n1,s.n2
        full=n2@n1 # nabla_a nabla_b v_c
        return full
def equiv(R,B):
    n=B.shape[0]; dV=R.shape[1]; k=B.ndim-1; A=0
    for al in (6,7):
        fa=f[:6,al,:6]; act=np.zeros_like(B)
        for r in range(k): act=act-np.moveaxis(np.tensordot(B,fa,axes=([1+r],[0])),-1,1+r)
        M=B.reshape(n,-1)@act.reshape(n,-1).T
        X=np.kron(R[al],np.eye(n))+np.kron(np.eye(dV),M); A=A+X.conj().T@X
    w,v=np.linalg.eigh(A); return v[:,w<1e-8].reshape(dV,n,-1)
_cache={}
def spaces(p,q):
    if (p,q) not in _cache:
        R,c=irrep(p,q); 
        _cache[p,q]=(R,c,equiv(R,sym_basis()),equiv(R,antisym_basis(3)),equiv(R,np.eye(6)),equiv(R,antisym_basis(2)))
    return _cache[p,q]
def scalars(sy,p,q,verbose=False,vecs=False):
    R,c,NS,N3,N1,N2=spaces(p,q)
    Mtt,Mtc,Mct,Mcc=sy.M
    nt,nc=NS.shape[2],N3.shape[2]
    M=np.block([[Mtt.on(R,NS,NS),Mtc.on(R,NS,N3)],[Mct.on(R,N3,NS),Mcc.on(R,N3,N3)]])
    C=[]
    if N1.shape[2]: C.append(np.hstack([sy.con_t.on(R,N1,NS),sy.con_c.on(R,N1,N3)]))
    if N2.shape[2]: C.append(np.hstack([np.zeros((N2.shape[2],nt)),sy.con_c2.on(R,N2,N3)]))
    if C:
        C=np.vstack(C); u,sv,vh=np.linalg.svd(C); r=(sv>1e-8).sum(); K=vh[r:].conj().T
    else: K=np.eye(nt+nc)
    m=K.conj().T@M@K; inv=abs(M@K-K@m).max() if K.shape[1] else 0
    if K.shape[1]==0: return np.array([]),0
    w,v=np.linalg.eig(m); o=np.argsort(w.real)
    if vecs: return w[o]*sy.L2,inv,(K@v)[:,o],nt,NS,N3
    return w[o]*sy.L2,inv
def solution(s1,s2):
    """alpha^2=(1/s1,1/s2,1); returns al2, flux in frame, sols"""
    a1,a2,a3=1/s1,1/s2,1.
    q1=2*a1/(3*a2*a3)*(a2**2-5*a1**2+a3**2-6*a2*a3+12*a1*(a2+a3))
    q2=2*a2/(3*a1*a3)*(a1**2-5*a2**2+a3**2-6*a1*a3+12*a2*(a1+a3))
    q3=1/(3*a1*a2*a3)*(5*(a1**4+a2**4)-(12*a1**2+12*a2**2+2*a1*a2)*a1*a2-6*(2*a1**3+2*a2**3-(a1+a2)*a1*a2)*a3-6*a1*a2*a3**2+12*(a1+a2)*a3**3-5*a3**4)
    return (a1,a2,a3),q1,q2,q3
def Sigma(s1,s2):
    a=(1/s1,1/s2,1.); e1=sum(a); e2=a[0]*a[1]+a[0]*a[2]+a[1]*a[2]; e3=a[0]*a[1]*a[2]
    return -(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9-4/9*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
def system(s1,s2):
    al2,q1,q2,q3=solution(s1,s2)
    f1=np.sqrt(max(q1,0)); f2=np.sqrt(max(q2,0))*(1 if q3>0 else -1)
    # j_i coordinate -> frame: j_i = e^{..}/al_i^2 ; G=R^2 *(f1(j1-j3)+f2(j2-j3)), R=1
    sy=Sys(al2,(f1/al2[0],f2/al2[1],-(f1+f2)/al2[2])); sy.f=(f1,f2); sy.q=(q1,q2,q3)
    L=np.sqrt(sy.L2); 
    sy.rho=(L*abs(f1)/4/min(al2[0],al2[1]+al2[2]),L*abs(f2)/4/min(al2[1],al2[0]+al2[2]),L*abs(f1+f2)/4/min(al2[2],al2[0]+al2[1]))
    return sy

# ---------- any other coset ----------
def structure(T):  # T: list of independent matrices, [T_I,T_J]=f^K_IJ T_K
    n=len(T); B=np.array(T).reshape(n,-1).T; pin=np.linalg.pinv(B); f=np.zeros((n,n,n))
    for i in range(n):
        for j in range(n):
            c=T[i]@T[j]-T[j]@T[i]; x=pin@c.reshape(-1); assert abs(B@x-c.reshape(-1)).max()<1e-10; f[:,i,j]=x.real
    return f
class GeoG:
    def __init__(s,f,a):
        s.a=np.array(a,float); a=s.a; C=np.einsum('cab,c,a,b->abc',f[:6,:6,:6],a,1/a,1/a)
        s.Gam=.5*(C-np.einsum('bca->abc',C)+np.einsum('cab->abc',C)); s.C=C; s.f=f
    def ricci(s):
        f=s.f; a=s.a; G=s.Gam.transpose(0,2,1) # G[a][c,b]: D_a e_b = G[a]_{cb} e_c
        R=np.zeros((6,6,6,6))
        for i in range(6):
            for j in range(6):
                M=G[i]@G[j]-G[j]@G[i]-np.einsum('c,cxy->xy',s.C[i,j],G)
                for al in range(6,f.shape[0]):
                    M-=f[al,i,j]/a[i]/a[j]*(f[:6,al,:6]*a[:,None]/a[None,:])
                R[i,j]=M   # R(ei,ej) e_b = M_{cb} e_c
        return np.einsum('icib->cb',R)
def make(f,a,om):
    geo=GeoG(f,a); old=globals()['Geo']; globals()['Geo']=lambda al2:geo
    try:
        # Sys builds omega from fl with j1=e12,j2=-e34,j3=e56 ; need general diag omega
        sy=Sys((1,1,1),(om[0],-om[1],om[2]))
    finally: globals()['Geo']=old
    Ric=geo.ricci(); G=sy.G; rhs=np.einsum('mpqr,npqr->mn',G,G)/12-np.eye(6)*np.sum(G*G)/144
    sy.err=abs(Ric-rhs).max(); sy.Ric=Ric; return sy
def equivG(R,B,f):
    n=B.shape[0]; dV=R.shape[1]; k=B.ndim-1; A=0
    for al in range(6,f.shape[0]):
        fa=f[:6,al,:6]; act=np.zeros_like(B)
        for r in range(k): act=act-np.moveaxis(np.tensordot(B,fa,axes=([1+r],[0])),-1,1+r)
        M=B.reshape(n,-1)@act.reshape(n,-1).T
        X=np.kron(R[al],np.eye(n))+np.kron(np.eye(dV),M); A=A+X.conj().T@X
    w,v=np.linalg.eigh(A); return v[:,w<1e-8].reshape(dV,n,-1)
def split(R,kill):
    """split rep into isotypic Casimir blocks (kill = Killing form inverse)"""
    C=-np.einsum('ij,iab,jbc->ac',kill,R,R,optimize=True); w,v=np.linalg.eigh((C+C.conj().T)/2); out=[]; i=0
    while i<len(w):
        j=i
        while j<len(w) and w[j]-w[i]<1e-6: j+=1
        V=v[:,i:j]; out.append((round(w[i],6),np.array([V.conj().T@r@V for r in R]))); i=j
    return out
def tensor(A,B): return np.array([np.kron(a,np.eye(B.shape[1]))+np.kron(np.eye(A.shape[1]),b) for a,b in zip(A,B)])
class Cache:
    def __init__(s,f): s.f=f; s.d={}
    def get(s,name,R):
        if name not in s.d: s.d[name]=(R,0,equivG(R,sym_basis(),s.f),equivG(R,antisym_basis(3),s.f),equivG(R,np.eye(6),s.f),equivG(R,antisym_basis(2),s.f))
        return s.d[name]
def spec(sy,sp):
    old=globals()['spaces']; globals()['spaces']=lambda p,q:sp
    try: return scalars(sy,0,0)
    finally: globals()['spaces']=old
