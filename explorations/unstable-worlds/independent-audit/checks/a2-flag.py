"""Reduced quadratic action for scalar fluctuations of AdS5 x SU(3)/T^2 (11D sugra).
Everything is finite matrices: tensor field in rep V  <->  tau in (T (x) V)^H,
frame derivative e_i <-> rho(T_i)/alpha_i.  See RESULT.md for the derivation."""
import numpy as np, itertools
from math import sqrt
from scipy.linalg import eigh, null_space, orth
from scipy.optimize import brentq

# ---------- su(3) in the source's normalisation (0-based indices) ----------
f=np.zeros((8,8,8))
def setf(a,b,c,v):
    for p,s in [((a,b,c),1),((b,c,a),1),((c,a,b),1),((b,a,c),-1),((a,c,b),-1),((c,b,a),-1)]:
        f[p[0]-1,p[1]-1,p[2]-1]=s*v
for a,b,c,v in [(1,5,4,1),(1,3,6,1),(2,4,6,1),(2,3,5,1),(3,4,7,1),(5,7,6,1),(1,2,7,2),(3,4,8,sqrt(3)),(5,6,8,sqrt(3))]:
    setf(a,b,c,v)
adj=np.array([f[:,I,:] for I in range(8)])           # rho(T_I)^K_J = f^K_{IJ}
def jacobi():
    return max(np.abs(adj[I]@adj[J]-adj[J]@adj[I]-np.einsum('k,kab->ab',f[:,I,J],adj)).max() for I in range(8) for J in range(8))

# ---------- geometry with values in V ----------
def antisym_basis(p): return list(itertools.combinations(range(6),p))
def form_tensors(p):
    B=antisym_basis(p); T=np.zeros((len(B),)+(6,)*p)
    for n,b in enumerate(B):
        for perm in itertools.permutations(range(p)):
            sgn=np.linalg.det(np.eye(p)[list(perm)]) if p else 1
            T[(n,)+tuple(b[i] for i in perm)]=round(sgn)
    return T   # |T|^2/p! = 1
def sym_tensors():
    out=[]
    for i in range(6):
        for j in range(i,6):
            t=np.zeros((6,6)); 
            if i==j: t[i,i]=1
            else: t[i,j]=t[j,i]=1/sqrt(2)
            out.append(t)
    return np.array(out)

class Flag:
    def __init__(s,s1,s2,rep='adj',f1f2=None,check=True):
        """R=alpha_3=1; alpha_1^2=1/s1, alpha_2^2=1/s2."""
        s.s1,s.s2=s1,s2
        a2=np.array([1/s1,1/s2,1.0]); s.a2=a2
        s.al=np.sqrt(np.repeat(a2,2)); al=s.al
        s.rho=adj if rep=='adj' else np.zeros((8,1,1)); s.V=s.rho.shape[1]
        s.D=np.array([s.rho[i]/al[i] for i in range(6)])       # e_i on V
        C=np.einsum('kij,k,i,j->kij',f[:6,:6,:6],al,1/al,1/al) # [e_i,e_j]=C_kij e_k + h
        s.C=C
        # Gam[k,i,j]=g(nabla_{e_i} e_j , e_k)
        s.Gam=0.5*(C-np.einsum('ijk->kij',C)+np.einsum('jki->kij',C))
        s.q=qvals(a2)
        q1,q2,q3=s.q
        if f1f2 is None:
            f1=sqrt(max(q1,0)); 
            f2=q3/f1 if f1>1e-9 else sqrt(max(q2,0))
            f1f2=(f1,f2)
        s.f1,s.f2=f1f2
        # G = R^2 *6 ( f1(j1-j3)+f2(j2-j3) );  orthonormal: j1=th12/a1^2, j2=-th34/a2^2, j3=th56/a3^2
        w=[s.f1/a2[0],-s.f2/a2[1],-(s.f1+s.f2)/a2[2]]          # 2-form coefs on th12,th34,th56
        G=np.zeros((6,)*4); T4=form_tensors(4); B4=antisym_basis(4)
        for (idx,c) in [((2,3,4,5),w[0]),((0,1,4,5),w[1]),((0,1,2,3),w[2])]:
            G+=c*T4[B4.index(idx)]
        s.G=G; s.G2=sum(x*x for x in w); s.w=w
        s.L2=24/s.G2                                          # (eom-L) -4/L^2=-|G|^2/6
        s.R5=-20/s.L2
        # Ricci of M6 from the connection acting on (co)vectors (trivial rep curvature incl. h-part)
        s.Ric=s.ricci()
        s.R6=np.trace(s.Ric)
        GG=np.einsum('mabc,nabc->mn',G,G)/6
        s.einst=np.abs(s.Ric-0.5*GG+np.eye(6)*s.G2/6).max()
    def ricci(s):
        # R(e_i,e_j)e_k = nab_i nab_j e_k - nab_j nab_i e_k - nab_[ei,ej] e_k, [,] includes h part acting by isotropy
        G=s.Gam; C=s.C; al=s.al
        Gm=[G[:,i,:] for i in range(6)]                       # matrix (Gm_i)_{kj}
        Riem=np.zeros((6,)*4)
        for i in range(6):
            for j in range(6):
                M=Gm[i]@Gm[j]-Gm[j]@Gm[i]-sum(C[k,i,j]*Gm[k] for k in range(6))
                # vertical: [e_i,e_j] > f^a_ij/(al al) T_a, nabla_{T_a}e_k=[T_a,e_k]
                for a in (6,7):
                    ad=np.array([[f[l,a,k]*al[l]/al[k] for k in range(6)] for l in range(6)])
                    M=M-f[a,i,j]/(al[i]*al[j])*ad
                Riem[:,:,i,j]=M
        return np.einsum('kjki->ij',Riem)
    # --- covariant derivative of lower-index tensor t[..., v]; new index first
    def nab(s,t):
        r=t.ndim-1
        out=np.einsum('iab,...b->i...a',s.D,t)
        for ax in range(r):
            tt=np.moveaxis(t,ax,0)
            x=np.einsum('lki,l...->ki...',s.Gam,tt)
            out=out-np.moveaxis(x,1,ax+1)
        return out
    def d(s,w):
        p=w.ndim-1
        n=s.nab(w); out=n.copy()
        for k in range(1,p+1):
            out=out+(-1)**k*np.moveaxis(n,0,k)
        return out
    # --- equivariant bases
    def equiv(s,T):
        """T: (N,6..) orthonormal tensor basis -> list of (6..,V) tensors solving rho(T_a) tau_k = f^i_{ak} tau_i"""
        N=T.shape[0]; V=s.V; r=T.ndim-1
        if r==0:
            E=np.concatenate([s.rho[a] for a in (6,7)])
            K=null_space(E) if np.abs(E).max()>0 else np.eye(V)
            return [K[:,i] for i in range(K.shape[1])]
        fl=T.reshape(N,-1); nrm=(fl**2).sum(1)
        rows=[]
        for a in (6,7):
            act=np.zeros_like(T)
            for ax in range(r):
                x=np.einsum('ik,ni...->nk...',f[:6,a,:6],np.moveaxis(T,ax+1,1))
                act+=np.moveaxis(x,1,ax+1)
            A=(act.reshape(N,-1)@fl.T/nrm).T          # action on coefficients
            rows.append(np.kron(np.eye(N),s.rho[a])-np.kron(A,np.eye(V)))
        E=np.concatenate(rows)
        K=null_space(E,rcond=1e-10)
        return [np.einsum('n...,nv->...v',T,K[:,i].reshape(N,V)) for i in range(K.shape[1])]

def qvals(a2):
    a,b,c=a2; R4=c**2   # R^2=alpha_3^2
    q1=2*a/(3*b*c*R4)*(b**2-5*a**2+c**2-6*b*c+12*a*(b+c))
    q2=2*b/(3*a*c*R4)*(a**2-5*b**2+c**2-6*a*c+12*b*(a+c))
    q3=(5*(a**4+b**4)-(12*a**2+12*b**2+2*a*b)*a*b-6*(2*a**3+2*b**3-(a+b)*a*b)*c-6*a*b*c**2+12*(a+b)*c**3-5*c**4)/(3*a*b*c*R4)
    return q1,q2,q3
def Sigma(s1,s2):
    a=np.array([1/s1,1/s2,1.]); e1=a.sum(); e2=a[0]*a[1]+a[0]*a[2]+a[1]*a[2]; e3=a.prod()
    return -(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9-4/9*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2

def ip(x,y): return float((x*y).sum())

class Quad:
    """Bilinear forms on X = (phi ; h ; c), plus gauge maps."""
    def __init__(s,F):
        s.F=F; I=np.eye(6)
        s.Phi=F.equiv(np.ones(1)); s.Vec=F.equiv(form_tensors(1)); s.H=F.equiv(sym_tensors())
        s.B2=F.equiv(form_tensors(2)); s.C3=F.equiv(form_tensors(3))
        for L,p in ((s.B2,2),(s.C3,6)):
            for i in range(len(L)): L[i]=L[i]   # coefficients orthonormal w.r.t. |.|^2=sum/p!
        nP,nH,nC=len(s.Phi),len(s.H),len(s.C3); s.n=(nP,nH,nC)
        G=F.G
        X=[(p,np.zeros((6,6,F.V)),np.zeros((6,)*3+(F.V,))) for p in s.Phi]
        X+=[(np.zeros(F.V),h,np.zeros((6,)*3+(F.V,))) for h in s.H]
        X+=[(np.zeros(F.V),np.zeros((6,6,F.V)),c) for c in s.C3]
        s.X=X; N=len(X)
        # precompute first-order objects
        def act(h):  # D_h G : derivation action on 4-form, V valued
            out=np.zeros((6,)*4+(F.V,))
            for ax in range(4):
                x=np.einsum('mlv,l...->m...v',h,np.moveaxis(G,ax,0))
                out+=np.moveaxis(x,0,ax)
            return out
        pre=[]
        for (p,h,c) in X:
            t=np.einsum('iiv->v',h)
            nh=F.nab(h); nnh=F.nab(nh)            # nnh[a,b,m,n]=nab_a nab_b h_mn
            gt=F.nab(t); ggt=F.nab(gt)
            dR=0.5*(np.einsum('cabcv->abv',nnh)+np.einsum('cbacv->abv',nnh)-np.einsum('ccabv->abv',nnh)-ggt)
            dRs=-np.einsum('mnv,mn->v',h,F.Ric)+np.einsum('ababv->v',nnh)-np.einsum('aav->v',ggt)
            gp=F.nab(p); dc=F.d(c); DG=act(h)
            GdF=np.einsum('abcd,abcdv->v',G,2*dc-DG)/24   # (|F|^2)_1
            pre.append(dict(p=p,h=h,c=c,t=t,dR=dR,dRs=dRs,gp=gp,dc=dc,DG=DG,F1=GdF))
        s.pre=pre
        Kin=np.zeros((N,N)); W=np.zeros((N,N))
        Ric,R6,R5,G2=F.Ric,F.R6,F.R5,F.G2
        GG=np.einsum('mabc,nabc->mn',G,G)/6
        for i,x in enumerate(pre):
            for j,y in enumerate(pre):
                hh=ip(x['h'],y['h']); tt=ip(x['t'],y['t']); pp=ip(x['p'],y['p'])
                # 2*L_kin  (coefficient of d q_i . d q_j)
                Kin[i,j]=24*pp+4*(ip(x['p'],y['t'])+ip(x['t'],y['p']))+0.5*(tt-hh)-ip(x['c'],y['c'])/6
                # second variation D^2 W [x,y]  (W_2 = 1/2 D^2W)
                h2=np.einsum('mav,nav->mn',x['h'],y['h'])
                g=(-0.5*ip(y['t'],np.einsum('abv,ab->v',x['h'],Ric))+0.25*tt*R6+2*np.sum(h2*Ric)
                   -ip(x['h'],y['dR'])-0.5*hh*R6+0.5*ip(x['t'],y['dRs']))
                g+=5*ip(x['p'],0.5*R6*y['t']+y['dRs'])+5*ip(y['p'],0.5*R6*x['t']+x['dRs'])+25*pp*R6+40*ip(x['gp'],y['gp'])
                # sqrt g |F|^2, second variation
                h2s=0.5*(h2+h2.T)
                F2=2*ip(x['dc'],y['dc'])/24-2*(ip(x['DG'],y['dc'])+ip(x['dc'],y['DG']))/24+ip(x['DG'],y['DG'])/24+np.sum(h2s*GG)
                F2+=0.5*(ip(x['t'],y['F1'])+ip(y['t'],x['F1']))+(0.25*tt-0.5*hh)*G2
                F2+=5*(ip(x['p'],0.5*G2*y['t']+y['F1'])+ip(y['p'],0.5*G2*x['t']+x['F1']))+25*pp*G2
                g+=-0.5*F2
                g+=R5*(9*pp+1.5*(ip(x['p'],y['t'])+ip(x['t'],y['p']))+0.25*tt-0.5*hh)
                W[i,j]=g
        s.Kin=Kin; s.W=W; s.asym=np.abs(W-W.T).max()
        s.GGcheck=None
        # gauge maps into X coordinates
        def coords(p,h,c):
            return np.array([ip(p,a) for a in s.Phi]+[ip(h,a)/ip(a,a) for a in s.H]+[ip(c,a)/ip(a,a) for a in s.C3])
        cols=[]
        for v in s.Vec:
            nv=F.nab(v); L=nv+np.swapaxes(nv,0,1)
            iG=np.einsum('mv,mabc->abcv',v,G)
            cols.append(coords(np.zeros(F.V),L,iG))
        s.nV=len(cols)
        for b in s.B2: cols.append(coords(np.zeros(F.V),np.zeros((6,6,F.V)),F.d(b)))
        s.Gauge=np.array(cols).T
        s.Lxi=s.Gauge[:,:s.nV]
        # |c|^2 weighting is in Kin; trace map
        s.tr=np.array([[ip(p,x['t'])/ip(p,p) for x in pre] for p in s.Phi])
    def physical(s,tol=1e-9):
        """Horizontal method: phi=-t/6, K-orthogonal complement of the gauge orbit."""
        nP,nH,nC=s.n; N=nP+nH+nC
        E=np.zeros((N,nH+nC)); E[nP:,:]=np.eye(nH+nC); E[:nP,:]=-s.tr[:,nP:]/6
        K=-(E.T@s.Kin@E); M=-(E.T@s.W@E)
        g=orth(s.Gauge[nP:],rcond=1e-9); s.rg=g.shape[1]
        P=null_space(g.T@K,rcond=1e-10)
        s.Kpos=np.linalg.eigvalsh(K)
        k=P.T@K@P; m=P.T@M@P; m=(m+m.T)/2
        ev,vec=eigh(m,k)
        # E_phi (E2) must vanish identically on the horizontal space
        s.resW=np.abs((s.W@E@P)[:nP]).max() if nP else 0; s.resK=np.abs((s.Kin@E@P)[:nP]).max() if nP else 0
        s.P=P; s.vec=P@vec; s.kphys=np.linalg.eigvalsh(k)
        return ev
    def algebraic(s,seed=0):
        """Independent elimination: random slice (algebraic gauge) for q=(h,c); phi,B,beta explicit and
        eliminated by their own (vector/tensor) equations E1=0,E_m=0,E_np=0."""
        nP,nH,nC=s.n; N=nP+nH+nC; rng=np.random.default_rng(seed)
        ng=s.Gauge.shape[1]
        rk=np.linalg.matrix_rank(s.Gauge,tol=1e-9)
        Q=np.zeros((N,nH+nC-rk)); Q[nP:]=np.linalg.qr(rng.normal(size=(nH+nC,nH+nC-rk)))[0]
        # X(q,u)= Q q + Phi phi - Gauge b
        U=np.zeros((N,nP+ng)); U[:nP,:nP]=np.eye(nP); U[:,nP:]=-s.Gauge
        T=s.tr
        # constraints:  6 phi + t(X)=0 ;  Gauge^T Kin X =0
        def con(Z): return np.vstack([6*Z[:nP]+T@Z, s.Gauge.T@s.Kin@Z])
        A=con(U); b=-con(Q)
        sol,_,rA,_=np.linalg.lstsq(A,b,rcond=1e-10)
        s.lsres=np.abs(A@sol-b).max(); s.rA=(rA,A.shape)
        Z=Q+U@sol
        k=-(Z.T@s.Kin@Z); m=-(Z.T@s.W@Z)
        return eigh((m+m.T)/2,(k+k.T)/2)[0],np.linalg.eigvalsh(k)

if __name__=='__main__':
    print('jacobi',jacobi())
    for (s1,s2) in [(2,2),(4,4)]:
        F=Flag(s1,s2); print('\n(s1,s2)=',s1,s2,'Sigma',Sigma(s1,s2),'einstein residual',F.einst,'f',F.f1,F.f2,'L2',F.L2)
        Q=Quad(F); print('dims phi,h,c',Q.n,'vec',Q.nV,'2forms',len(Q.B2),'asym W',Q.asym)
        print('W on gauge',np.abs(Q.W@Q.Gauge).max(),'rank Lxi',np.linalg.matrix_rank(Q.Lxi,tol=1e-9))
        ev=Q.physical(); print('gauge rank',Q.rg,'nphys',len(ev),'E2 residuals',Q.resW,Q.resK,'min K',Q.kphys.min())
        print('m2L2',np.round(ev*F.L2,10))
        ev2,k2=Q.algebraic(); print('alt gauge diff',np.abs(ev-ev2).max(),'minK',k2.min(),'lsres',Q.lsres)
