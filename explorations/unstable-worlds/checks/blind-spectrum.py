"""Blind check of AdS5 x M6 stability in 11d supergravity. Usage: blind-spectrum.py COMMAND
  flag-ke | points | scan A 12 | scan B 26 | high S REP | singlets | checks | cp3 | s2 | gr
(needs numpy, scipy; a few seconds to a minute each, except scans and dim-64 blocks, which take minutes)

AdS5-scalar fluctuations of AdS5 x G/H with internal four-form flux, by harmonic analysis.
Sections of a homogeneous bundle W in the isotypic block of an irrep V are matrices A in Hom_H(V,W);
in an orthonormal frame e_a = T_a/alpha_a the Levi-Civita derivative is nabla_a A = -A rho(e_a) + Gamma_a.A"""
import sys, itertools
import numpy as np
from scipy.linalg import null_space

def comm(a,b): return a@b-b@a

# ---------- irreps: matrices of a fixed antihermitian basis T_a -----------
def top_component(R1,R2,ladd,cart,tol=1e-9):
    """highest-weight component of R1xR2. ladd: lowering ops as coefficient vectors in basis T."""
    d1,d2=R1.shape[1],R2.shape[1]; I1,I2=np.eye(d1),np.eye(d2)
    T=[np.kron(a,I2)+np.kron(I1,b) for a,b in zip(R1,R2)]
    low=[sum(c*t for c,t in zip(l,T)) for l in ladd]
    # highest weight vector = tensor of highest weight vectors (killed by raising = low^dagger)
    def hw(R):
        ups=np.vstack([sum(c*t for c,t in zip(l,R)).conj().T for l in ladd]); n=null_space(ups,rcond=1e-9)
        assert n.shape[1]==1; return n[:,0]
    v=np.kron(hw(R1),hw(R2)); Q=[v/np.linalg.norm(v)]; front=[Q[0]]
    while front:
        new=[]
        for u in front:
            for L in low:
                w=L@u
                for _ in range(2):
                    M=np.array(Q); w=w-M.T@(M.conj()@w)
                if np.linalg.norm(w)>1e-8:
                    w=w/np.linalg.norm(w); Q.append(w); new.append(w)
        front=new
    Q=np.array(Q).T
    return np.array([Q.conj().T@t@Q for t in T])

def irrep(funds,label,ladd):
    n=len(funds[0]); R=None
    for f,k in zip(funds,label):
        for _ in range(k):
            R=f if R is None else top_component(R,f,ladd,None)
    return np.zeros((n,1,1),complex) if R is None else R

# ---------- coset geometry -----------
class Coset:
    def __init__(s,T0,im,ih,alpha):
        """T0: antihermitian generators (faithful rep), orthogonal wrt trace; im/ih index lists; alpha per im"""
        s.T0=np.array(T0); N=len(T0); s.im=list(im); s.ih=list(ih); s.al=np.array(alpha,float); s.N=N
        G=np.array([[-np.trace(a@b).real for b in T0] for a in T0]); assert np.allclose(G,np.diag(np.diag(G)))
        s.f=np.zeros((N,N,N))
        for a in range(N):
            for b in range(N):
                c=comm(T0[a],T0[b]); s.f[:,a,b]=[(-np.trace(t@c).real)/G[k,k] for k,t in enumerate(T0)]
        n=len(im); s.n=n
        m=np.ix_(im,im,im); al=s.al
        F=s.f[m]*al[:,None,None]/(al[None,:,None]*al[None,None,:])   # [e_a,e_b]=F^c_ab e_c + h
        s.F=F
        # Gamma[a][c,b]: nabla_a e_b = Gamma^c_ab e_c ; Koszul in orthonormal frame
        s.Gam=np.zeros((n,n,n))
        for a in range(n):
            for b in range(n):
                for c in range(n):
                    s.Gam[a,c,b]=.5*(F[c,a,b]-F[a,b,c]+F[b,c,a])
        s.adh=np.array([s.f[np.ix_(im,[h],im)][:,0,:]*(al[:,None]/al[None,:]) for h in ih])
        for x in s.adh: assert np.allclose(x,-x.T),"metric not H invariant"
        # curvature
        R=np.zeros((n,)*4); fh=s.f[np.ix_(ih,im,im)]/(al[None,:,None]*al[None,None,:])
        for a in range(n):
            for b in range(n):
                R[:,:,a,b]=comm(s.Gam[a],s.Gam[b])-np.einsum('c,cij->ij',F[:,a,b],s.Gam)-np.einsum('h,hij->ij',fh[:,a,b],s.adh)
        s.Riem=R; s.Ric=np.einsum('cacb->ab',R)
    def act(s,M,A,rank):
        """M (n x n) acting as derivation on the first `rank` indices of A[...,v,(batch)]"""
        out=np.zeros(A.shape,complex)
        for i in range(rank): out=out+np.moveaxis(np.tensordot(M,A,axes=(1,i)),0,i)
        return out
    def setrep(s,R):
        s.R=np.array(R); s.Rm=s.R[s.im]/s.al[:,None,None]; s.dV=s.R.shape[1]
    def D(s,A):
        """A[i1..ir,v,batch] -> [a,i1..ir,v,batch]"""
        r=A.ndim-2; out=[]
        for a in range(s.n):
            x=-np.moveaxis(np.tensordot(A,s.Rm[a],axes=(r,0)),-1,r)
            if r: x=x+s.act(s.Gam[a],A,r)
            out.append(x)
        return np.array(out)
    def basis(s,elems):
        """H-equivariant maps V->W; elems: list of orthonormal tensors spanning W. returns A[i..,v,batch]"""
        W=np.array(elems); k=len(W); r=W.ndim-1; dV=s.dV
        C=0
        for h,x in zip(s.ih,s.adh):
            WW=s.act(x,np.moveaxis(W,0,-1),r)            # [i..,k]
            m=np.tensordot(W.reshape(k,-1).conj(),WW.reshape(-1,k),axes=(1,0))   # k' k
            K=np.kron(m,np.eye(dV))-np.kron(np.eye(k),s.R[h].T)
            C=C+K.conj().T@K
        if len(s.ih)==0: C=np.zeros((k*dV,)*2)
        w,U=np.linalg.eigh(C); N=U[:,w<1e-9]
        X=N.reshape(k,dV,-1)
        return np.tensordot(np.moveaxis(W,0,-1),X,axes=(r,0))

def sym_basis(n):
    out=[]
    for i in range(n):
        for j in range(i,n):
            x=np.zeros((n,n)); x[i,j]=x[j,i]=1; out.append(x/np.linalg.norm(x))
    return out
def perm_sign(p):
    s=1; p=list(p)
    for i in range(len(p)):
        for j in range(i): s*= 1 if p[j]<p[i] else -1
    return s
def form(n,idx):
    x=np.zeros((n,)*len(idx))
    for p in itertools.permutations(range(len(idx))): x[tuple(idx[i] for i in p)]=perm_sign(p)
    return x
def form_basis(n,p):
    out=[form(n,i) for i in itertools.combinations(range(n),p)]
    return [x/np.linalg.norm(x) for x in out]
def antid(X,p):
    """X[a,i1..ip,...]=nabla_a c -> dc"""
    out=X
    for i in range(1,p+1):
        out=out-np.swapaxes(X,0,i)
    return out
def ext(c,A): return antid(c.D(A),A.ndim-2)
def codiff(c,A):  # d^dagger = -nabla^m A_m..
    return -np.einsum('aa...->...',c.D(A))
def hodge(c,A):
    p=A.ndim-2
    out=-np.einsum('aa...->...',c.D(ext(c,A)))
    if p>0:
        d=codiff(c,A); out=out+(ext(c,d))
    return out

def scalar_spectrum(c,F,rep,checks=True):
    """returns m^2 L^2 of all AdS5 scalars in block rep, with diagnostics."""
    n=c.n; c.setrep(rep)
    F2=np.sum(F*F)/24; L2=24/F2
    FF=np.einsum('mabc,nabc->mn',F,F)
    Bh=c.basis(sym_basis(n)); Bc=c.basis(form_basis(n,3))
    nh,nc=Bh.shape[-1],Bc.shape[-1]; N=nh+nc
    if N==0: return None
    dV=c.dV
    h=np.concatenate([Bh,np.zeros(Bh.shape[:-1]+(nc,))],-1).astype(complex)
    C=np.concatenate([np.zeros(Bc.shape[:-1]+(nh,)),Bc],-1).astype(complex)
    g=np.eye(n)
    H=np.einsum('mm...->...',h); pi=-H/3; tr=5*pi+H
    Dh=c.D(h); D2h=c.D(Dh)
    D2s=c.D(c.D(tr))
    dc=ext(c,C)
    dF2=(1/12)*np.tensordot(F,dc,axes=4)-(1/6)*np.tensordot(FF,h,axes=2)
    X=(1/12)*np.tensordot(F.reshape(n,-1),dc.reshape(n,n**3,dV,N),axes=(1,1))  # F_nabc dc_mabc -> [n,m]
    rhs=X+np.swapaxes(X,0,1)
    FFef=np.einsum('mabe,nabf->mnef',F,F)
    rhs=rhs-(3/12)*np.tensordot(FFef,h,axes=2)-(1/6)*h*F2-(1/6)*np.multiply.outer(g,dF2)
    a1=-np.einsum('aamn...->mn...',D2h)
    y=np.einsum('pmnp...->mn...',D2h); a1=a1+y+np.swapaxes(y,0,1)-D2s
    Mh=a1-2*rhs
    # Maxwell
    S=.5*np.multiply.outer(F,tr)
    hF=np.tensordot(F,h,axes=(3,1))            # F_mnp e h_qe -> [m n p v b q]? index order: m n p, q, v,b
    # hF[m,n,p,q]=F_{mnpe} h_{qe}; total = sum over slots
    # F_{mnpe}h_{qe} is slot 4; slot k obtained by antisymmetry
    t=hF
    tot=t-np.swapaxes(t,3,2)-np.swapaxes(t,3,1)-np.swapaxes(t,3,0)
    S=S-tot
    Mc=-np.einsum('aa...->...',c.D(dc))-np.einsum('aa...->...',c.D(S))
    # constraints
    K1=np.einsum('nnm...->m...',Dh)-c.D(4*pi+H)-(1/6)*np.tensordot(F.reshape(n,-1),C.reshape(-1,dV,N),axes=(1,0))
    # sign: F_{m npq}c_{npq}
    K2=np.einsum('aa...->...',c.D(C))
    fl=lambda x: x.reshape(-1,N)
    K=np.vstack([fl(K1),fl(K2)])
    B=np.vstack([fl(h),fl(C)]); M=np.vstack([fl(Mh),fl(Mc)])
    Nn=null_space(K,rcond=1e-10) if np.abs(K).max()>1e-10 else np.eye(N)
    if Nn.shape[1]==0: return dict(m2=np.array([]),N=N,L2=L2)
    BN=B@Nn; MN=M@Nn
    P=BN.conj().T@MN
    res=np.abs(MN-BN@P).max()       # constraint surface preserved?
    w,U=np.linalg.eig(P)
    vec=Nn@U
    # unused (mu nu) equation: -1/2(m2+box)pi = -(1/6)(pi F2 + dF2)
    lhs=-.5*(fl(pi)@vec*w+fl(np.einsum('aa...->...',c.D(c.D(pi))))@vec)
    r2=np.abs(lhs+(1/6)*(fl(pi)@vec*F2+fl(dF2)@vec)).max()
    o=np.argsort(w.real); w=w[o]; vec=vec[:,o]
    fh=np.sum(np.abs(vec[:nh])**2,0)/np.sum(np.abs(vec)**2,0)
    tr_=np.sum(np.abs(fl(H)@vec)**2,0)
    return dict(m2=w.real*L2,im=np.abs(w.imag).max()*L2,res=res,r2=r2,N=N,nphys=Nn.shape[1],fh=fh,trace=tr_,L2=L2,vec=vec,nh=nh,nc=nc)

# ---------- groups -----------
def su_gens(N):
    T=[];lab=[]
    for i in range(N):
        for j in range(i+1,N):
            a=np.zeros((N,N),complex);a[i,j]=a[j,i]=-1j; b=np.zeros((N,N),complex); b[i,j]=-1;b[j,i]=1
            T+= [a,b]; lab+=[(i,j,0),(i,j,1)]
    for k in range(1,N):
        d=np.zeros(N); d[:k]=1; d[k]=-k; T.append(-1j*np.diag(d)*np.sqrt(2/(k*(k+1)))); lab.append(('c',k))
    return np.array(T),lab
def su_ladd(N,lab):
    out=[]
    for i in range(N-1):
        v=np.zeros(len(lab),complex); v[lab.index((i,i+1,0))]=1j; v[lab.index((i,i+1,1))]=1; out.append(v/2)  # E_{i+1,i}
    return out
def antisym2(R):
    N=R.shape[1]; pr=list(itertools.combinations(range(N),2)); Q=np.zeros((N*N,len(pr)))
    for k,(i,j) in enumerate(pr): Q[i*N+j,k]=2**-.5;Q[j*N+i,k]=-2**-.5
    I=np.eye(N); return np.array([Q.T@(np.kron(t,I)+np.kron(I,t))@Q for t in R])

# ==== Kahler-Einstein: Hodge spectra by type and table 2 of 0810.2707 ====

def pq_basis(J,p,q):
    n=len(J); P=(np.eye(n)-1j*J.T)/2   # projector on (1,0) index: J acts V_m J^m_n...
    r=p+q
    if r==0: return [np.array(1.0+0j)]
    out=[]
    for B in form_basis(n,r):
        tot=0
        for hol in itertools.combinations(range(r),p):
            x=B.astype(complex)
            for i in range(r): x=np.moveaxis(np.tensordot(P if i in hol else P.conj(),x,axes=(1,i)),0,i)
            tot=tot+x
        out.append(tot.ravel())
    M=np.array(out).T; U,S,_=np.linalg.svd(M,full_matrices=False); k=(S>1e-9).sum()
    assert np.allclose(S[:k],1), S
    return [U[:,i].reshape((n,)*r) for i in range(k)]
def tp_spectrum(c,J,p,q,c2):
    """transverse primitive (p,q)-forms in the block of the current rep"""
    n=c.n;r=p+q
    B=c.basis(pq_basis(J,p,q)); N=B.shape[-1]
    if N==0: return np.array([])
    L=hodge(c,B); rows=[]
    if r>0: rows.append(codiff(c,B).reshape(-1,N))
    if p>0 and q>0: rows.append(np.tensordot(J,B,axes=([0,1],[0,1])).reshape(-1,N))
    K=np.vstack(rows) if rows else np.zeros((1,N))
    Nn=null_space(K,rcond=1e-10) if np.abs(K).max()>1e-10 else np.eye(N)
    if Nn.shape[1]==0: return np.array([])
    BN=(B.reshape(-1,N))@Nn; LN=L.reshape(-1,N)@Nn; G=BN.conj().T@BN; P=np.linalg.solve(G,BN.conj().T@LN)
    assert np.abs(LN-BN@P).max()<1e-8, np.abs(LN-BN@P).max()
    return np.sort(np.linalg.eigvals(P).real)/c2
def m2_from(lam,kind):
    s=np.sqrt
    if kind=='11': return [2*(lam+2-s(16*lam+4)),2*(lam+2+s(16*lam+4))] if lam>1e-8 else [8.]
    if kind=='1': return [2*(s(lam+1)-1)**2,2*(s(lam+1)+1)**2]
    if kind=='0':
        if lam<1e-8: return [24.]
        d=s((lam+6)**2-lam*(lam-4)); return [2*(lam+4),2*(lam+6-d),2*(lam+6+d)]
    return [2*lam]
def predict(c,J,c2):
    out=[];info={}
    for (p,q),k in {(0,0):'0',(1,0):'1',(0,1):'1',(1,1):'11',(2,0):'x',(0,2):'x',(2,1):'x',(1,2):'x'}.items():
        l=tp_spectrum(c,J,p,q,c2); info[p,q]=l
        for x in l: out+=m2_from(x,k)
    return np.sort(out),info
def compare(pred,m2,tol=1e-6):
    m=list(m2); miss=[]
    for x in pred:
        i=np.argmin([abs(x-y) for y in m]) if m else None
        if m and abs(m[i]-x)<tol: m.pop(i)
        else: miss.append(x)
    return miss,m
def ke_run(c,J,reps,name):
    F=2*(np.einsum('ab,cd->abcd',J,J)-np.einsum('ac,bd->abcd',J,J)+np.einsum('ad,bc->abcd',J,J))
    Ric=c.Ric[0,0]; assert np.allclose(c.Ric,Ric*np.eye(6)); c2=Ric/2; F=F*np.sqrt(c2)
    F2=np.sum(F*F)/24; FF=np.einsum('mabc,nabc->mn',F,F)
    c.setrep(np.zeros((c.N,1,1))); print(name,'eom',np.abs(c.Ric-FF/12+np.eye(6)*F2/6).max(),'dJ',np.abs(ext(c,J[...,None,None])).max(),'L2c2',24/F2*c2)
    for lb,R in reps:
        r=scalar_spectrum(c,F,R)
        if r is None: print(lb,'none'); continue
        c.setrep(R); p,info=predict(c,J,c2); miss,left=compare(p,r['m2'])
        print(lb,'dim',R.shape[1],'m2L2',np.round(r['m2'],4).tolist(),'res %.0e %.0e'%(r['res'],r['r2'])); print('    ',{k:np.round(v,4).tolist() for k,v in info.items() if len(v)})
        print('    absent',np.round(miss,4).tolist(),'unassigned',np.round(left,4).tolist())
def other(cmd):
    if cmd=='cp3':
        T,lab=su_gens(4); ladd=su_ladd(4,lab); im=[lab.index((0,j,k)) for j in (1,2,3) for k in (0,1)]; ih=[i for i in range(15) if i not in im]
        c=Coset(T,im,ih,[1]*6); J=sum(form(6,(2*i,2*i+1)) for i in range(3))
        f4=T; f6=antisym2(T); f4b=T.conj(); f=[f4,f6,f4b]
        ke_run(c,J,[(l,irrep(f,l,ladd)) for l in [(0,0,0),(1,0,1),(0,2,0),(0,1,2),(2,0,2),(0,0,4)]],'CP3')
    if cmd=='s2':
        s=np.array([[[0,-1j],[-1j,0]],[[0,-1],[1,0]],[[-1j,0],[0,1j]]]); s1,_=su_gens(2)
        def R3(js):
            t2,l2=su_gens(2); ld=su_ladd(2,l2); rs=[irrep([t2],[2*j],ld) for j in js]; d=[r.shape[1] for r in rs]; out=[]
            for k in range(3):
                for a in range(3):
                    m=[np.eye(x) for x in d]; m[k]=rs[k][a]; out.append(np.kron(np.kron(m[0],m[1]),m[2]))
            return np.array(out)
        T0=[]
        for k in range(3):
            for a in range(3): 
                z=np.zeros((6,6),complex); z[2*k:2*k+2,2*k:2*k+2]=s1[a]; T0.append(z)
        c=Coset(T0,[0,1,3,4,6,7],[2,5,8],[1]*6); J=sum(form(6,(2*i,2*i+1)) for i in range(3))
        ke_run(c,J,[(l,R3(l)) for l in [(0,0,0),(1,0,0),(1,1,0),(1,1,1)]],'S2^3')
    if cmd=='gr':
        pr=list(itertools.combinations(range(5),2)); T=[]
        for i,j in pr: z=np.zeros((5,5),complex); z[i,j]=-1;z[j,i]=1; T.append(z)
        T=np.array(T); im=[pr.index((a,b)) for b in (2,3,4) for a in (0,1)]; ih=[i for i in range(10) if i not in im]
        c=Coset(T,im,ih,[1]*6); J=sum(form(6,(2*i,2*i+1)) for i in range(3))
        # Cartan H1=-i.. rot(01), H2=rot(23); find lowering ops as simultaneous eigenvectors
        ad=lambda k: c.f[:,k,:]
        H1,H2=ad(pr.index((0,1))),ad(pr.index((2,3))); w,U=np.linalg.eig(-1j*(H1*10+H2*1)); 
        # positive roots: eigen +10+-1,+10, +1 ; simple: e1-e2 (9), e2 (1); lowering eigen -9,-1
        low=[U[:,np.argmin(abs(w+x))] for x in (9,1)]
        # spinor
        s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.+0j,-1])]; I=np.eye(2)
        g=[np.kron(s[0],I),np.kron(s[1],I),np.kron(s[2],s[0]),np.kron(s[2],s[1]),np.kron(s[2],s[2])]
        S=np.array([.5*g[i]@g[j] for i,j in pr])
        def chk(R): return max(np.abs(comm(R[a],R[b])-sum(c.f[k,a,b]*R[k] for k in range(10))).max() for a in range(10) for b in range(10))
        sg=1 if chk(S)<1e-9 else -1; S=S if sg==1 else np.array([-x for x in S]) if chk(-S)<1e-9 else S
        assert chk(S)<1e-9
        f=[T,S]
        ke_run(c,J,[(l,irrep(f,l,low)) for l in [(0,0),(1,0),(0,2),(2,0),(1,2),(0,4)]],'Gr2(R5) [a,b]: a=vector,b=spinor')

# ==== flag manifold family of 2610.08939 ====
T3,lab3=su_gens(3); ladd3=su_ladd(3,lab3); FUND=[T3,T3.conj()]
def flag(a2): return Coset(T3,range(6),[6,7],np.sqrt(np.repeat(np.array(a2,float),2)))
W4=[form(6,(2,3,4,5)),form(6,(0,1,4,5)),form(6,(0,1,2,3))]
def q123(a2):
    A,B,C=a2; e=A*B*C   # squares; R=1 convention: f_i in units R^-2 -> here G=*(f1(j1-j3)+f2(j2-j3))
    q1=2*A/(3*B*C)*(B*B-5*A*A+C*C-6*B*C+12*A*(B+C))
    q2=2*B/(3*A*C)*(A*A-5*B*B+C*C-6*A*C+12*B*(A+C))
    q3=1/(3*e)*(5*(A**4+B**4)-(12*A*A+12*B*B+2*A*B)*A*B-6*(2*A**3+2*B**3-(A+B)*A*B)*C-6*A*B*C*C+12*(A+B)*C**3-5*C**4)
    return q1,q2,q3
def flux(a2):
    q1,q2,q3=q123(a2); f1=np.sqrt(max(q1,0)); f2=np.sign(q3)*np.sqrt(max(q2,0))
    A,B,C=a2
    # j1=w1/A, j2=-w2/B, j3=w3/C
    return f1/A*W4[0]-f2/B*W4[1]-(f1+f2)/C*W4[2],(f1,f2)
def Sigma(a2):
    A,B,C=a2;e1=A+B+C;e2=A*B+A*C+B*C;e3=A*B*C
    return -(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9-4/9*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
def a2s(s1,s2): return (1/s1,1/s2,1.)
def eom(c,F):
    F2=np.sum(F*F)/24; FF=np.einsum('mabc,nabc->mn',F,F)
    r=np.abs(c.Ric-FF/12+np.eye(6)*F2/6).max()
    c.setrep(np.zeros((8,1,1))); G=F[...,None,None]
    return r,np.abs(antid(c.D(G),4)).max(),np.abs(codiff(c,G)).max()
_c={}
def rep(p,q):
    if (p,q) not in _c: _c[p,q]=irrep(FUND,(p,q),ladd3)
    return _c[p,q]
def g(u): return Sigma((np.exp(-u[0]),np.exp(-u[1]),1.))/ (sum([np.exp(-u[0]),np.exp(-u[1]),1.]))**8
def grad(u,h=1e-5): return np.array([(g(u+h*e)-g(u-h*e))/(2*h) for e in np.eye(2)])
def newton(u,t=None,u0=None):
    for _ in range(30):
        G=grad(u); u=u-G*g(u)/(G@G)
        if abs(g(u))<1e-15: break
    return u
def trace(s0,ds=.02,nmax=5000,sgn=1):
    u=newton(np.log(np.array(s0,float))); st=u.copy(); out=[u]; G=grad(u); t=sgn*np.array([-G[1],G[0]])/np.linalg.norm(G)
    for k in range(nmax):
        v=newton(u+ds*t); G=grad(v); t2=np.array([-G[1],G[0]])/np.linalg.norm(G); 
        if t2@t<0: t2=-t2
        u,t=v,t2; out.append(u)
        if k>5 and np.linalg.norm(u-st)<ds*.6: return np.array(out),True
    return np.array(out),False
def low(a2,rp,k=3):
    c=flag(a2);F,f=flux(a2); e=eom(c,F); r=scalar_spectrum(c,F,rep(*rp)); return r,e,f
def pt(s,reps=((0,0),(1,1),(3,0),(2,2)),k=4):
    s=np.exp(newton(np.log(np.array(s,float)))); a2=a2s(*s); o=[];chk=0
    for rp in reps:
        r,e,f=low(a2,rp); o.append(np.round(r['m2'][:k],4).tolist()); chk=max(chk,r['res'],r['r2'],r['im'],*e)
    print('s=(%.5f,%.5f) t=%.4f'%(s[0],s[1],f[1]/f[0] if f[0] else np.inf),*[f'{rp}:{x}' for rp,x in zip(reps,o)],'chk %.0e'%chk,flush=True)

# ==== cross-checks ====

def linop(c,F,h,C,pi):
    n=6;g=np.eye(n);F2=np.sum(F*F)/24;FF=np.einsum('mabc,nabc->mn',F,F)
    H=np.einsum('mm...->...',h); tr=5*pi+H; D2h=c.D(c.D(h)); dc=ext(c,C)
    dF2=(1/12)*np.tensordot(F,dc,axes=4)-(1/6)*np.tensordot(FF,h,axes=2)
    X=(1/12)*np.einsum('nabc,mabc...->mn...',F,dc); rhs=X+np.swapaxes(X,0,1)-.25*np.einsum('mabe,nabf,ef...->mn...',F,F,h,optimize=True)-(1/6)*h*F2-(1/6)*np.multiply.outer(g,dF2)
    y=np.einsum('pmnp...->mn...',D2h); Mh=-np.einsum('aamn...->mn...',D2h)+y+np.swapaxes(y,0,1)-c.D(c.D(tr))-2*rhs
    S=.5*np.multiply.outer(F,tr); t=np.tensordot(F,h,axes=(3,1)); S=S-(t-np.swapaxes(t,3,2)-np.swapaxes(t,3,1)-np.swapaxes(t,3,0))
    Mc=-np.einsum('aa...->...',c.D(dc))-np.einsum('aa...->...',c.D(S))
    Mmu=-.5*np.einsum('aa...->...',c.D(c.D(pi)))+(1/6)*(pi*F2+dF2)
    return Mh,Mc,Mmu
# (2)
def dd(c,A):   # exterior derivative via structure constants only
    r=A.ndim-2; X=np.array([-np.moveaxis(np.tensordot(A,c.Rm[a],axes=(r,0)),-1,r) for a in range(c.n)])   # e_a A
    out=antid(X,r)
    # -sum_{i<j} pairs: + (-1)^{i+j} A([e_i,e_j],...)
    Y=np.tensordot(c.F,A,axes=(0,0))      # [i,j,rest]
    from itertools import combinations
    for i,j in combinations(range(r+1),2):
        out=out+(-1)**(i+j)*np.moveaxis(Y,(0,1),(i,j))
    return out

def R6(a): A,B,C=a; e=A*B*C; r=lambda x,y,z:(x*x-y*y-z*z+6*y*z)/e; return 2*(r(A,B,C)+r(B,A,C)+r(C,A,B))
# G = sum_i g_i (jj)_i , (jj)_1=j2j3 etc; closed for any g?  d(jj)=0 always; exact part (1,1,1).  |j2j3|^2=1/(B C)^2
def G2(a,g): A,B,C=a; return (g[0]/(B*C))**2+(g[1]/(A*C))**2+(g[2]/(A*B))**2
def V4(l,ch,g0): a=np.exp(l); v=np.prod(a); return (-R6(a)+.5*G2(a,g0+ch))*v**(-2/3)   # E-frame: vol6=prod(a) -> factor vol^(-2/3)
def V3(l,g0):
    a=np.exp(l); A,B,C=a; w=np.array([1/(B*C)**2,1/(A*C)**2,1/(A*B)**2]); ch=-(w@g0)/w.sum(); return V4(l,ch,g0)
def hess(f,x,h=1e-3):
    n=len(x);H=np.zeros((n,n));I=np.eye(n)*h
    for i in range(n):
        for j in range(n): H[i,j]=(f(x+I[i]+I[j])-f(x+I[i]-I[j])-f(x-I[i]+I[j])+f(x-I[i]-I[j]))/(4*h*h)
    return H
def singlets(s):
    s=np.exp(newton(np.log(np.array(s,float)))); a=np.array(a2s(*s)); F,(f1,f2)=flux(a); A,B,C=a
    # coefficients on w-basis: j1=w1,j2=-w2,j3=w3; W4[0]=e3456 = (B C) w2w3 = -(BC) j2j3 ...
    g0=np.array([-F[2,3,4,5]*B*C, F[0,1,4,5]*A*C, -F[0,1,2,3]*A*B]); x=np.log(a)
    g3=np.array([(V3(x+e,g0)-V3(x-e,g0))/2e-5 for e in np.eye(3)*1e-5]); 
    # kinetic: metric h=diag dlog a_i twice each: (1/4)[tr dl dl] + (1/3)... Einstein-frame DeWitt metric: L=R - 1/4 h_ij h_ij -(1/12) h^2 (D=5), 2 V-> normalise
    K=0.25*2*np.eye(3)+(1/12)*4*np.ones((3,3))  # L_kin=-K dl dl
    # E-frame potential relation: L = R - K dl dl - V  with R5E=(5/3)V => -20/L_E^2=(5/3)V
    v=np.prod(a); V0=V3(x,g0); LE2=-12/V0
    m3=np.linalg.eigvals(np.linalg.solve(2*K,hess(lambda y:V3(y,g0),x))).real*LE2
    # 3-form psi~: C=(ch/4) psi~ , |psi~|^2=4/(ABC); L=-1/2|F4|^2 -> -(1/2)(dch)^2 *(1/16)*4/(ABC)
    K4=np.zeros((4,4));K4[:3,:3]=K;K4[3,3]=.5/(4*A*B*C); y0=np.append(x,0.)
    m4=np.linalg.eigvals(np.linalg.solve(2*K4,hess(lambda y:V4(y[:3],y[3],g0),y0))).real*LE2
    r=low(a,(0,0))[0]['m2']
    print(np.round(s,5),'grad %.0e'%np.abs(g3).max(),'\n  3-scalar (paper)',np.round(np.sort(m3),4),'\n  4-scalar potential',np.round(np.sort(m4),4),'\n  11d linearised   ',np.round(r,4))

PTS=[(2,2),(1,5.785),(4,4),(4.6271,4.6271),(2.87736,6.65331),(3.55091,6.34568)]
def flag_ke():
    a2=a2s(2,2); c=flag(a2); F,f=flux(a2); c2=c.Ric[0,0]/2; J=-form(6,(0,1))+form(6,(2,3))+form(6,(4,5)); r=np.sqrt
    ex={(0,0):[0,6],(1,1):[9-r(33),8,12,9+r(33)],(3,0):[12,20],(0,3):[12,20],(2,2):[17-r(65),19-r(73),16,18,20,17+r(65),19+r(73)]}
    for rp in ex:
        s=scalar_spectrum(c,F,rep(*rp)); c.setrep(rep(*rp)); p,info=predict(c,J,c2); miss,left=compare(p,s['m2'])
        print(rp,'m2L2',np.round(s['m2'],5).tolist()); print('   transverse primitive eigenvalues / c^2',{k:np.round(v,5).tolist() for k,v in info.items() if len(v)})
        print('   closed forms for (1,1) good to %.0e'%np.abs(info[1,1]-np.array(ex[rp])).max(),'| in table 2 but absent here',np.round(miss,4).tolist(),'| not from forms (anti-hermitian metric)',np.round(left,4).tolist())
def scan_curve(which,k):
    if which=='A': C,_=trace((2,2)); s=np.exp(C); s=s[(s[:,1]>=s[:,0]-1e-6)&(s[:,0]>=.999)]
    else: C,_=trace((4,4)); s=np.exp(C); s=s[(s[:,1]>=s[:,0]-.03)]
    for p in s[::max(1,len(s)//k)]: pt(p,((0,0),(1,1),(3,0),(2,2)),2)
if __name__=='__main__':
    cmd=sys.argv[1] if len(sys.argv)>1 else 'help'
    if cmd=='flag-ke': flag_ke()
    elif cmd=='points': [pt(s) for s in PTS]
    elif cmd=='scan': scan_curve(sys.argv[2],int(sys.argv[3]))      # A = triangle, B = boomerang
    elif cmd=='high': pt(eval(sys.argv[2]),(eval(sys.argv[3]),),6)  # e.g. high "(2.87736,6.65331)" "(3,3)"
    elif cmd=='singlets': [singlets(s) for s in PTS]
    elif cmd=='checks':
        for s in [(2,2),(2.87736,6.65331),(3.55091,6.34568),(1.3,3.7)]:
            s=np.exp(newton(np.log(np.array(s,float)))); a2=a2s(*s); c=flag(a2);F,_=flux(a2)
            for rp in [(1,1),(3,0),(2,2)]:
                c.setrep(rep(*rp)); xi=c.basis([np.eye(6)[i] for i in range(6)]).astype(complex)
                d=c.D(xi); h=d+np.swapaxes(d,0,1); C=np.einsum('mnpq,m...->npq...',F,xi)
                out=linop(c,F,h,C,0*np.einsum('mm...->...',h))
                print(np.round(s,4),rp,'gauge modes',xi.shape[-1],'|h|max %.2f'%np.abs(h).max(),'violation',['%.0e'%np.abs(x).max() for x in out])
        for s in [(2,2),(2.87736,6.65331)]:
            a2=a2s(*np.exp(newton(np.log(np.array(s,float))))); c=flag(a2); c2=c.Ric[0,0]/2 if s==(2,2) else 1
            for rp in [(0,0),(1,1),(3,0),(2,2)]:
                c.setrep(rep(*rp)); B1=c.basis(form_basis(6,1)); B2=c.basis(form_basis(6,2)); B3=c.basis(form_basis(6,3))
                n2=B2.shape[-1]; v=lambda x: x.reshape(-1,x.shape[-1])
                D1=v(B2).conj().T@v(dd(c,B1))/np.sqrt(2)*np.sqrt(1) if B1.shape[-1] else np.zeros((n2,1)); D2=v(B3).conj().T@v(dd(c,B2))
                # norms: |w|^2=sum/p!; basis unit in full-sum norm -> rescale
                L=D2.conj().T@D2*(2/6)+ (D1*np.sqrt(2))@(D1*np.sqrt(2)).conj().T*(1/2)
                e1=np.linalg.eigvalsh(L)/c2; e2=np.sort(np.linalg.eigvals(v(B2).conj().T@v(hodge(c,B2))).real)/c2
                print(s,rp,'2-form Hodge, d only:',np.round(e1[:8],6),'max diff to connection method %.0e'%np.abs(e1-e2).max())
    elif cmd in ('cp3','s2','gr'): other(cmd)
    else: print(__doc__)
