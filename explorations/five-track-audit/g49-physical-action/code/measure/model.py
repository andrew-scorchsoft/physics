"""k D(-1) on one D3: SWY zero-mode action at C_{D^2}=1, built from scratch.
Bosons x (real, orthonormal): a_mu^b, chi_a^b, then Re w, Im w. S_B = sum_j c_j q_j(x)^2.
Fermions psi=(lambda^{adot}_A{}^b, theta^{alpha A b}, mubar^A_i, mu^A_i); S_F = 1/2 psi^T M(x) psi."""
import numpy as np
def gens(k,su=False):
    G=[]
    if not su: G.append(np.eye(k,dtype=complex)/np.sqrt(k))
    for m in range(1,k):
        d=np.zeros(k); d[:m]=1; d[m]=-m; G.append(np.diag(d/np.sqrt(m*(m+1))).astype(complex))
    for i in range(k):
        for j in range(i+1,k):
            A=np.zeros((k,k),complex);A[i,j]=A[j,i]=1/np.sqrt(2);G.append(A)
            B=np.zeros((k,k),complex);B[i,j]=-1j/np.sqrt(2);B[j,i]=1j/np.sqrt(2);G.append(B)
    return np.array(G)
def eps3():
    e=np.zeros((3,3,3))
    for a,b,c in((0,1,2),(1,2,0),(2,0,1)): e[a,b,c]=1;e[b,a,c]=-1
    return e
def thooft():
    e=eps3();eta=np.zeros((3,4,4));etb=np.zeros((3,4,4))
    eta[:,:3,:3]=e;etb[:,:3,:3]=e
    for a in range(3): eta[a,3,a]=1;eta[a,a,3]=-1;etb[a,3,a]=-1;etb[a,a,3]=1
    return eta,etb
eta,etb=thooft()
Sig=np.concatenate([eta,1j*etb]).astype(complex); Sigb=np.concatenate([-eta,1j*etb]).astype(complex)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
# 4-vector order mu=(1,2,3,4) with sigma^4=1, sigma^i=i tau^i
sig4=np.array([1j*pauli[0],1j*pauli[1],1j*pauli[2],np.eye(2)])
ep=np.array([[0,1],[-1,0]],complex)
class Model:
    def __init__(s,k,d3=True,cenA=True,suchi=False,s1=1,s2=1,s3=1,etasign=None,y4=1j):
        """cenA: a,theta restricted to su(k) (centred). suchi: chi,lambda too (pure IKKT)."""
        s.k=k;s.d3=d3
        T=gens(k); s.T=T; TA=gens(k,True) if cenA else T; TC=gens(k,True) if suchi else T
        s.TA,s.TC=TA,TC; nA,nC=len(TA),len(TC); s.nA,s.nC=nA,nC
        s.nb=4*nA+6*nC+(4*k if d3 else 0)
        s.oC=4*nA; s.oW=4*nA+6*nC
        s.nf=8*nC+8*nA+(8*k if d3 else 0)
        # ---- fermion tensor M_i
        M=np.zeros((s.nb,s.nf,s.nf),complex)
        L=lambda ad,A,b:(ad*4+A)*nC+b
        Th=lambda al,A,b:8*nC+(al*4+A)*nA+b
        Mb=lambda A,i:8*nC+8*nA+A*k+i
        Mu=lambda A,i:8*nC+8*nA+4*k+A*k+i
        def add(i,p,q,c):  # term c * psi_p psi_q in S_F
            M[i,p,q]+=c;M[i,q,p]-=c
        cm=lambda X,Y:X@Y-Y@X
        for a in range(6):
            for c in range(nC):
                x=s.oC+a*nC+c
                f=np.array([[np.trace(TC[b]@cm(TC[c],TC[d])) for d in range(nC)] for b in range(nC)])
                g=np.array([[np.trace(TA[b]@cm(TC[c],TA[d])) for d in range(nA)] for b in range(nA)])
                for A in range(4):
                    for B in range(4):
                        for u in range(2):
                            for v in range(2):
                                if ep[u,v]==0: continue
                                if Sigb[a,A,B]!=0:
                                    for b,d in np.argwhere(abs(f)>1e-14):
                                        add(x,L(u,A,b),L(v,B,d),-s1*Sigb[a,A,B]*ep[u,v]*f[b,d])
                                if Sig[a,A,B]!=0:
                                    for b,d in np.argwhere(abs(g)>1e-14):
                                        add(x,Th(u,A,b),Th(v,B,d),-s2*Sig[a,A,B]*ep[u,v]*g[b,d])
                        if d3 and Sig[a,A,B]!=0:   # -2i Sigma mubar^A mu^B chi : Tr(mu^B_i ... ) -> mubar_i chi_ij mu_j
                            for i in range(k):
                                for j in range(k):
                                    if abs(TC[c][i,j])>1e-14: add(x,Mb(A,i),Mu(B,j),-2j*y4*Sig[a,A,B]*TC[c][i,j])
        for m in range(4):
            for c in range(nA):
                x=m*nA+c
                h=np.array([[np.trace(cm(TA[b],TA[c])@TC[d]) for d in range(nC)] for b in range(nA)])
                for A in range(4):
                    for al in range(2):
                        for ad in range(2):
                            if sig4[m,al,ad]==0: continue
                            for b,d in np.argwhere(abs(h)>1e-14): add(x,Th(al,A,b),L(ad,A,d),-sig4[m,al,ad]*h[b,d])
        if d3:
            # w_{adot,i}=re+i im ; wbar^{adot}=conj ; wbar_{adot}=s3*eps_{adot bdot} wbar^{bdot}
            for ad in range(2):
                for i in range(k):
                    for r,ph in((0,1),(1,1j)):
                        x=s.oW+(ad*k+i)*2+r
                        for A in range(4):
                            for j in range(k):
                                for d in range(nC):
                                    # i mubar_j lam_{ji} w_i
                                    if abs(TC[d][j,i])>1e-14: add(x,Mb(A,j),L(ad,A,d),1j*ph*TC[d][j,i])
                                    # i wbar_i lam_{ij} mu_j (mu lambda order as in SWY)
                                    if abs(TC[d][i,j])>1e-14:
                                        for bd in range(2):
                                            if ep[bd,ad]!=0: add(x,Mu(A,j),L(bd,A,d),1j*s3*ep[bd,ad]*np.conj(ph)*TC[d][i,j])
        s.M=M
        # ---- bosonic quadratic forms: S=sum c q^2, q=x^T Q x (Q symmetric)
        Qs=[];cs=[]
        def push(coef,ent):
            Q=np.zeros((s.nb,s.nb))
            for (p,q),v in ent.items(): Q[p,q]+=v/2;Q[q,p]+=v/2
            if abs(Q).max()>1e-13: Qs.append(Q);cs.append(coef)
        def proj(X): return np.array([np.trace(X@t) for t in T])
        def commform(coef,o1,T1,n1,o2,T2,n2,out=None):
            P=np.array([[proj(1j*cm(t1,t2)).real for t2 in T2] for t1 in T1])
            for e in range(len(T)):
                ent={}
                for p in range(n1):
                    for q in range(n2):
                        if abs(P[p,q,e])>1e-14: ent[(o1+p,o2+q)]=ent.get((o1+p,o2+q),0)+P[p,q,e]
                push(coef,ent)
        for a in range(6):
            for b in range(a+1,6): commform(4.,s.oC+a*nC,TC,nC,s.oC+b*nC,TC,nC)   # 2C * (-Tr[,]^2) both orders
            for m in range(4): commform(1.,s.oC+a*nC,TC,nC,m*nA,TA,nA)
        if d3:
            for a in range(6):
                for ad in range(2):
                    for j in range(k):
                        re={};im={}
                        for c in range(nC):
                            for i in range(k):
                                t=TC[c][j,i]; X=s.oC+a*nC+c; w=s.oW+(ad*k+i)*2
                                re[(X,w)]=t.real;re[(X,w+1)]=-t.imag;im[(X,w)]=t.imag;im[(X,w+1)]=t.real
                        push(1.,re);push(1.,im)
        es=eta if etasign is None else etasign
        for c in range(3):
            for e in range(len(T)):
                ent={}
                for m in range(4):
                    for n in range(4):
                        if es[c,m,n]==0: continue
                        for p in range(nA):
                            for q in range(nA):
                                v=(es[c,m,n]*np.trace(1j*cm(TA[p],TA[q])@T[e])).real
                                if abs(v)>1e-14: ent[(m*nA+p,n*nA+q)]=ent.get((m*nA+p,n*nA+q),0)+v
                if d3:  # (W^c)_{ij}=w_i^{T}.. : W_ij = sum wbar^{ad}_j tau_{ad bd} w_{bd,i}
                    for u in range(2):
                        for v in range(2):
                            tv=-np.conj(pauli[c,u,v])  # w_adot lower index: W^c=w^up^dag tau w^up
                            if tv==0: continue
                            for i in range(k):
                                for j in range(k):
                                    t=T[e][j,i]*tv
                                    if abs(t)<1e-14: continue
                                    P=s.oW+(u*k+j)*2;R=s.oW+(v*k+i)*2
                                    # conj(w_uj) w_vi = (r-i s)(r'+i s')
                                    for (p,q,z) in((P,R,1),(P+1,R+1,1),(P,R+1,1j),(P+1,R,-1j)):
                                        val=(t*z).real
                                        if val: ent[(p,q)]=ent.get((p,q),0)+val
                push(1/16.,ent)
        s.Q=np.array(Qs);s.c=np.array(cs)
    def SB(s,x): return ((np.einsum('...i,qij,...j->...q',x,s.Q,x,optimize=True))**2)@s.c
def pf(A):
    """Pfaffian by skew elimination with pivoting."""
    A=A.astype(complex).copy();n=len(A);r=1+0j
    for i in range(0,n-1,2):
        p=i+1+np.argmax(abs(A[i,i+1:]))
        if p!=i+1:
            A[[i+1,p]]=A[[p,i+1]];A[:,[i+1,p]]=A[:,[p,i+1]];r=-r
        v=A[i,i+1]
        if v==0:return 0j
        r*=v
        if i+2<n:
            u=A[i,i+2:]/v;w=A[i+1,i+2:]
            A[i+2:,i+2:]+=-np.outer(u,w)+np.outer(w,u)
    return r
