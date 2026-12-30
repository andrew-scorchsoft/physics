"""Gauge-UNFIXED linearised 11D sugra on AdS5 x SU(3)/T^2, spin-0 modes with values in an SU(3) rep.
Everything is algebra with 11D arrays in an orthonormal frame: indices 0..3 = x^i/z, 4 = dz/z, 5..10 = flag.
phi = z^Delta, box phi = Delta(Delta-4)/L^2 phi.  Last array axis = rep index a (Frobenius reciprocity)."""
import numpy as np, itertools
from math import factorial
from background import *

def flag_f():
    f=np.zeros((9,9,9))      # f[K,I,J]:  [T_I,T_J]=f^K_IJ T_K , indices 1..8 as in dark.tex
    s3=3**.5
    for (k,i,j,v) in [(1,5,4,1),(1,3,6,1),(2,4,6,1),(2,3,5,1),(3,4,7,1),(5,7,6,1),(1,2,7,2),(3,4,8,s3),(5,6,8,s3)]:
        for p in itertools.permutations(range(3)):
            sgn=np.linalg.det(np.eye(3)[list(p)]); q=[(k,i,j)[t] for t in p]; f[q[0],q[1],q[2]]=sgn*v
    f=f[1:,1:,1:]
    J=np.einsum('mil,ljk->mijk',f,f); J=J+J.transpose(0,2,3,1)+J.transpose(0,3,1,2)
    assert abs(J).max()<1e-12,'Jacobi'
    return f
F=flag_f()
RHO8=np.stack([F[:,I,:] for I in range(8)])   # rho(T_I)^a_b=f^a_{Ib}
EPS=None
eta=np.diag([-1.]+[1.]*10); et=np.diag(eta)

def antisym(T,p):
    """antisymmetrise the first p axes, weight 1/p!"""
    out=np.zeros_like(T); rest=tuple(range(p,T.ndim))
    for q in itertools.permutations(range(p)):
        sg=round(np.linalg.det(np.eye(p)[list(q)])); out=out+sg*T.transpose(q+rest)
    return out/factorial(p)

class BG:
    def __init__(s,s1,s2,rho=RHO8,fluxsign=1,check=True):
        A=A_of_s(s1,s2); x,r=x2(A); s.A=[float(a) for a in A]
        # 2-form H=*_6 G has frame components h_a on j_a (unit): from closure/coclosure  G=R^2*(f1 j1+f2 j2-(f1+f2) j3)
        # x_a = R^4 f_a^2/alpha_a^4 (f_3=-(f1+f2)); sign choice fixed by f1+f2+f3=0
        m=[mp.sqrt(abs(x[i]))*A[i] for i in range(3)]
        best=min(((abs(m[0]*a+m[1]*b+m[2]*c),(a,b,c)) for a in(1,-1) for b in(1,-1) for c in(1,-1)),key=lambda t:t[0])
        s.fluxres=float(best[0]); sg=best[1]; s.fl=[float(sg[i]*m[i])*fluxsign for i in range(3)]
        h=[s.fl[i]/s.A[i] for i in range(3)]         # orthonormal-frame components
        s.L2=float(24/sum(x)); s.L=s.L2**.5
        s.rho=rho; s.n=rho.shape[1]
        sc=np.array([np.sqrt(s.A[i//2]) for i in range(6)]); s.sc=sc
        # frame structure constants  [E_A,E_B]=C[A,B,D]E_D  (+ vertical)
        C=np.zeros((11,11,11))
        for i in range(4): C[4,i,i]=1/s.L; C[i,4,i]=-1/s.L
        for i in range(6):
            for j in range(6):
                for k in range(6): C[5+i,5+j,5+k]=F[k,i,j]*sc[k]/sc[i]/sc[j]
        Cl=np.einsum('abd,d->abd',C,et)
        # Koszul: g(D_A E_B,E_C)=1/2(C_ABC-C_BCA+C_CAB)
        s.Gam=.5*(Cl-Cl.transpose(2,0,1)+Cl.transpose(1,2,0))    # Gam[A,B,C]
        s.GamU=np.einsum('abc,c->abc',s.Gam,et)                    # D_A E_B = GamU[A,B,C] E_C
        s.X=np.zeros((11,s.n,s.n))
        for i in range(6): s.X[5+i]=-rho[i]/sc[i]                  # (X_i T)_b=-T_a rho_i^a_b
        # G : (orientation 123456 up to sign: j1=12, j2=-34, j3=56)
        # *_6 of (h1 e12 - h2 e34 + h3 e56) = h1 e3456 - h2 e1256 + h3 e1234
        G=np.zeros((11,)*4)
        for v,ix in [(h[0],(7,8,9,10)),(-h[1],(5,6,9,10)),(h[2],(5,6,7,8))]:
            for q in itertools.permutations(range(4)):
                G[tuple(ix[t] for t in q)]=v*round(np.linalg.det(np.eye(4)[list(q)]))
        s.G=G; s.G2=np.einsum('abcd,abcd',G,G)
        if check: s.check_bg()
    # ---- covariant derivative of lower-index tensor with p slots and rep index last
    def D(s,T,p,Del):
        out=np.einsum('...a,mab->m...b',T,s.X)
        out[4]+=Del/s.L*T
        for k in range(p):
            t=np.tensordot(s.GamU,T,axes=(2,k))       # (M,B,rest)
            out-=np.moveaxis(t,1,k+1)
        return out
    def ricci(s):
        """R(A,B)E_D for homogeneous space incl. vertical part, contracted"""
        Gm=np.transpose(s.GamU,(0,2,1))   # Gm[A]^C_B
        C=np.zeros((11,11,11)); 
        C=s.GamU-s.GamU.transpose(1,0,2)
        R=np.einsum('acd,bde->abce',Gm,Gm)-np.einsum('bcd,ade->abce',Gm,Gm)-np.einsum('abd,dce->abce',C,Gm)
        # vertical: -ad([Ei,Ej]_h) on the tangent space
        for i in range(6):
            for j in range(6):
                for al in (6,7):
                    R[5+i,5+j,5:,5:]-=F[al,i,j]/s.sc[i]/s.sc[j]*(F[:6,al,:6]*s.sc[:,None]/s.sc[None,:])
        s.Riem=R       # R[A,B]^C_E
        return np.einsum('abae->be',R)
    def check_bg(s):
        R=s.ricci(); s.Ric=R
        T=np.einsum('mabc,nabc->mn',s.G,s.G)/12-eta*s.G2/144
        s.bgres=abs(R-T).max(); assert s.bgres<1e-9,(s.bgres)
        g=s.G[...,None]*np.ones(1)
        Xs=s.X; s.X=np.zeros((11,1,1)); DG=s.D(g,4,0); s.X=Xs
        s.divG=abs(np.einsum('mmnpqa,m->npqa',DG,et)).max(); s.dG=abs(antisym(DG,5)).max()
        assert s.divG<1e-10 and s.dG<1e-10
    # ---- linearised equations
    def lin(s,h,c,Del):
        """h[MN a], c[MNP a] lower frame components.  Returns dX_MN=d(R_MN-T'_MN), dcalE_MN, dM^{NPQ} (=d nabla_M G^{MNPQ}), dG"""
        up=lambda T,p:np.einsum(T,list(range(T.ndim)),*[z for k in range(p) for z in (et,[k])],list(range(T.ndim)))
        Dh=s.D(h,2,Del); DDh=s.D(Dh,3,Del)          # DDh[P,Q,M,N]=D_P D_Q h_MN
        tr=np.einsum('mma,m->a',h,et); dtr=s.D(tr,0,Del); ddtr=s.D(dtr,1,Del)
        a=np.einsum('pmnpa,p->mna',DDh,et)           # D^P D_M h_NP
        box=np.einsum('ppmna,p->mna',DDh,et)
        dR=.5*(a+a.transpose(1,0,2)-box-ddtr)
        Dc=s.D(c,3,Del); dG=4*antisym(Dc,4)
        G=s.G
        t=np.einsum('mpqr,npqra->mna',up(G,4) if False else G,dG)   # G purely internal -> no signs
        GG3=np.einsum('mpqr,nsqr->mnps',G,G)
        dT=(t+t.transpose(1,0,2))/12-np.einsum('mnps,psa->mna',GG3,h)/4
        GG1=np.einsum('pabc,qabc->pq',G,G)
        dG2=2*np.einsum('abcd,abcde->e',G,dG)-4*np.einsum('pq,pqa->a',GG1,h)
        dT-=(h*s.G2+eta[:,:,None]*dG2)/144
        dXX=dR-dT
        dE=dXX-.5*eta[:,:,None]*np.einsum('mma,m->a',dXX,et)
        # d(G^{MNPQ})+1/2 h G^{MNPQ}, kept with lower indices
        hG=np.einsum('mxa,xnpq->mnpqa',h,G)       # h_M^X G_XNPQ (X internal)
        hG=hG-hG.transpose(1,0,2,3,4)-hG.transpose(2,1,0,3,4)-hG.transpose(3,1,2,0,4)
        P=dG-hG+.5*np.einsum('mnpq,a->mnpqa',G,tr)
        dM=np.einsum('mmnpqa,m->npqa',s.D(P,4,Del),et)
        s.dG2=dG2; s.dR=dR
        # Chern-Simons: eps G dG needs dG with <=2 flag legs
        s.CS=max(abs(dG[:5,:5]).max(),0)
        return dXX,dE,dM,dG
    # ---- H-invariant internal tensors
    def inv(s,p,sym):
        N=6**p*s.n
        # generic: build ops on tensors, project
        if p==0: B=[np.array([1.])]; basis=np.eye(1)
        if p==0: els=[np.array(1.)]
        elif sym: 
            els=[]
            for i in range(6):
                for j in range(i,6):
                    e=np.zeros((6,6)); e[i,j]=e[j,i]=1/np.sqrt(1 if i==j else 2); els.append(e)
        else:
            els=[]
            for ix in itertools.combinations(range(6),p):
                e=np.zeros((6,)*p)
                for q in itertools.permutations(range(p)): e[tuple(ix[t] for t in q)]=round(np.linalg.det(np.eye(p)[list(q)]))/np.sqrt(factorial(p))
                els.append(e)
        els=np.array(els).reshape(len(els),-1)
        rows=[]
        for al in (6,7):
            ad=F[:6,al,:6]        # f^i_{al j}; planes have equal scale so frame rescaling is trivial
            op=np.zeros((6**p,6**p))
            for k in range(p): op+=np.kron(np.kron(np.eye(6**k),ad),np.eye(6**(p-k-1)))
            m=els@op.T@els.T if p else np.zeros((1,1))     # action on tensor coefficients
            rows.append(np.kron(m.T,np.eye(s.n))-np.kron(np.eye(len(els)),s.rho[al].T))
        M=np.concatenate(rows); u,sv,vt=np.linalg.svd(M)
        r=(sv>1e-9).sum(); ns=vt[r:]
        return [ (v.reshape(len(els),s.n).T@els).T.reshape((6,)*p+(s.n,)) for v in ns]
