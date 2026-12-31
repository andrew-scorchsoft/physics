import sys
from act import *
A8=np.int64
def mulmod(a,b): return (a.astype(object)*b.astype(object))%P
class Model:
    def __init__(s,k,c1,c2,c3,m,n1,n2,C,q,kap=1,etaU=None,qw=1,adjonly=False,qa=1,tT=True):
        # B = -2C[chi,chi]^2 - q[chi,a]^2 + qw chi^2 wbw + (1/16C) sum_c (qw W^c + kap*i*eta^c[a,a])^2 ; qa sign check on a^4 handled through kap^2
        s.tT=tT; s.k=k; s.C=C; s.q=q; s.kap=kap; s.qw=qw; s.eta=etaS if etaU is None else etaU; s.fund=0 if adjonly else 1
        s.nb=10*k*k+4*k; s.nf=16*k*k+8*k
        # boson index: X[M,i,j] M=0..3 a, 4..9 chi ; w[ad,i]; wb[ad,i]
        s.X=lambda M,i,j: M*k*k+i*k+j
        s.w=lambda d,i: 10*k*k+d*k+i
        s.wb=lambda d,i: 10*k*k+2*k+d*k+i
        s.L=lambda d,A,i,j: (d*4+A)*k*k+i*k+j
        s.T=lambda al,A,i,j: (8+al*4+A)*k*k+i*k+j
        s.mu=lambda A,i: 16*k*k+A*k+i
        s.mb=lambda A,i: 16*k*k+4*k+A*k+i
        T={}
        def add(I0,f,g,v):  # term v * X_I * psi_f psi_g -> M_I antisym (S = 1/2 psi M psi)
            v=int(v)%P
            if v:
                T[(I0,f,g)]=(T.get((I0,f,g),0)+v)%P; T[(I0,g,f)]=(T.get((I0,g,f),0)-v)%P
        R=range(k)
        def comm(form,M,f,g,c): # c * Tr f_{p}[X_M,g_{q}] form[p,q]
            for (p,q_),v in form.items():
                for i in R:
                    for j in R:
                        for l in R:
                            add(s.X(M,j,l),f(p,i,j),g(q_,l,i),c*v)
                            add(s.X(M,l,i),f(p,i,j),g(q_,j,l),-c*v)
        Lf=lambda p,i,j: s.L(p[0],p[1],i,j); Tf=lambda p,i,j: s.T(p[0],p[1],i,j)
        for a in range(6):
            comm({((d,A),(e,B)):Sigb[a,A,B]*ed[d,e] for d in(0,1) for e in(0,1) for A in range(4) for B in range(4) if ed[d,e] and Sigb[a,A,B]},4+a,Lf,Lf,c1)
            comm({((d,A),(e,B)):Sig[a,A,B]*eu[d,e] for d in(0,1) for e in(0,1) for A in range(4) for B in range(4) if eu[d,e] and Sig[a,A,B]},4+a,Tf,Tf,c2)
        for m_ in range(4):
            f=mm(eu,sg[m_])
            comm({((d,A),(e,A)):f[d,e] for d in(0,1) for e in(0,1) for A in range(4) if f[d,e]},m_,Tf,Lf,c3)
        if s.fund:
            for a in range(6):
                for A in range(4):
                    for B in range(4):
                        if Sig[a,A,B]:
                            for i in R:
                                for j in R: add(s.X(4+a,j,i),s.mb(A,j),s.mu(B,i),m*Sig[a,A,B])
            for A in range(4):
                for i in R:
                    for j in R:
                        for d in(0,1):
                            # n1 mubar^{Aj} w_{d i} lam^d_A[i,j]... (w_i mubar^j) is matrix (i,j); Tr with lam_{ji}
                            add(s.w(d,i),s.mb(A,j),s.L(d,A,j,i),n1)
                            for e in(0,1):
                                if ed[d,e]: add(s.wb(e,j),s.mu(A,i),s.L(d,A,j,i),n2*ed[d,e])
        s.T3=T
        it=np.array([(a,b,c,v) for (a,b,c),v in T.items()],dtype=object)
        s.i0=it[:,0].astype(int); s.i1=it[:,1].astype(int); s.i2=it[:,2].astype(int); s.v=it[:,3]
    def unpack(s,x):
        k=s.k; X=x[:10*k*k].reshape(10,k,k); w=x[10*k*k:10*k*k+2*k].reshape(2,k); wb=x[10*k*k+2*k:].reshape(2,k)
        return X,w,wb
    def B(s,x):
        X,w,wb=s.unpack(x); k=s.k; C=s.C
        c=lambda a,b:(a.dot(b)-b.dot(a))%P
        r=0
        for a in range(6):
            for b in range(6):
                F=c(X[4+a],X[4+b]); r-=2*C*int(np.trace(F.dot(F)))
            for m in range(4):
                F=c(X[4+a],X[m]); r-=s.q*int(np.trace(F.dot(F)))
        i16=inv(16*C)
        ww=np.array([[ [[w[d,i]*wb[e,j]%P for j in range(k)] for i in range(k)] for e in(0,1)] for d in(0,1)],dtype=object) # [d][e][i][j] = w_{d i} wb^{e j}
        chi2=sum(X[4+a].dot(X[4+a]) for a in range(6))%P
        if s.fund: r+=s.qw*int(np.trace(chi2.dot(ww[0,0]+ww[1,1])))
        for cc in range(3):
            G=O(k,k)
            if s.fund:
                for d in(0,1):
                    for e in(0,1): G=G+s.qw*(tau[cc,d,e] if s.tT else tau[cc,e,d])*ww[d,e]   # wb^e tau_e^d w_d
            for m in range(4):
                for n in range(4):
                    if s.eta[cc,m,n]: G=G+s.kap*I*s.eta[cc,m,n]*c(X[m],X[n])
            G=G%P; r+=i16*int(np.trace(G.dot(G)))
        return int(r)%P
    def grad(s,x):
        g=O(s.nb); i12=inv(12)
        for I0 in range(s.nb):
            if not s.fund and I0>=10*s.k**2: continue
            f=[]
            for t in(1,-1,2,-2):
                y=x.copy(); y[I0]=(y[I0]+t)%P; f.append(s.B(y))
            g[I0]=(8*(f[0]-f[1])-(f[2]-f[3]))*i12%P
        return g
    def M(s,x):
        m=O(s.nf,s.nf); vals=(s.v*x[s.i0])%P
        np.add.at(m,(s.i1,s.i2),vals); return m%P
    def rnd(s,rng):
        x=np.array([rng.randrange(P) for _ in range(s.nb)],dtype=object); k=s.k
        for M in range(4): x[s.X(M,k-1,k-1)]=(-sum(x[s.X(M,i,i)] for i in range(k-1)))%P
        if not s.fund: x[10*k*k:]=0
        return x
def solve(mod,seed=1,tr=True,verbose=False,npts=None):
    k=mod.k; rng=random.Random(seed); R=range(k)
    # K unknowns: each is list of (boson I, fermion alpha, coef)
    Ks=[]
    for M in range(10):
        for p in range(16):
            Ks.append([(mod.X(M,i,j),p*k*k+i*k+j) for i in R for j in R])
    if mod.fund:
        for d in(0,1):
            for A in range(4):
                Ks.append([(mod.w(d,i),mod.mu(A,i)) for i in R]); Ks.append([(mod.wb(d,i),mod.mb(A,i)) for i in R])
    if tr and k>1:
        for M in range(4,10):
            for p in range(16): Ks.append([(mod.X(M,i,i),p*k*k+j*k+j) for i in R for j in R])
    nK=len(Ks); rows=[]
    # cubic condition
    byI=[[] for _ in range(mod.nb)]
    nf=mod.nf
    MI=np.zeros((mod.nb,nf,nf),dtype=object); 
    np.add.at(MI,(mod.i0,mod.i1,mod.i2),mod.v)
    KI=O(nK,mod.nb,0)
    ncub=nK+25
    def bil(u,v):
        r=O(mod.nb); np.add.at(r,mod.i0,(mod.v*u[mod.i1]%P)*v[mod.i2]%P); return r%P
    for _ in range(ncub):
        u,v,w=[np.array([rng.randrange(P) for _ in range(nf)],dtype=object) for _ in range(3)]
        b=[(u,bil(v,w)),(v,bil(w,u)),(w,bil(u,v))]
        rows.append([sum(int(z[al])*int(bb[I0]) for z,bb in b for I0,al in Kk)%P for Kk in Ks])
    cub=[list(map(int,r)) for r in rows]
    rk=nmod_mat(len(cub),nK,[z for r in cub for z in r],P).rank()
    # F unknowns
    nF=16*104 + (160 if mod.fund else 0) if mod.fund else 16*100
    if mod.fund==0: nF=1600
    tot=nK+nF
    neq=nf
    if npts is None: npts=tot//neq*2+6 if k==1 else tot//(neq-8)+6
    big=[r+[0]*nF for r in cub]
    for _ in range(npts):
        x=mod.rnd(rng); X,w,wb=mod.unpack(x); g=mod.grad(x); m=mod.M(x)
        cols=[]
        for Kk in Ks:
            c=[0]*nf
            for I0,al in Kk: c[al]=(c[al]+int(g[I0]))%P
            cols.append(c)
        words=[ (X[M].dot(X[N])%P).reshape(-1) for M in range(10) for N in range(10)]
        if mod.fund: words+=[np.array([w[d,i]*wb[e,j]%P for i in R for j in R],dtype=object) for d in(0,1) for e in(0,1)]
        for p in range(16):
            sub=m[:,p*k*k:(p+1)*k*k]
            Wm=np.array(words,dtype=object).T
            c=(sub.dot(Wm))%P
            cols+= [list(map(int,c[:,q])) for q in range(c.shape[1])]
        if mod.fund:
            W1=np.array([X[M].dot(w[d])%P for M in range(10) for d in(0,1)],dtype=object).T
            W2=np.array([wb[d].dot(X[M])%P for M in range(10) for d in(0,1)],dtype=object).T
            for A in range(4):
                c=m[:,[mod.mu(A,i) for i in R]].dot(W1)%P; cols+=[list(map(int,c[:,q])) for q in range(20)]
                c=m[:,[mod.mb(A,i) for i in R]].dot(W2)%P; cols+=[list(map(int,c[:,q])) for q in range(20)]
        big+=[list(r) for r in zip(*cols)]
    big=[r for r in big if any(r)]
    Mx=nmod_mat(len(big),tot,[int(z) for r in big for z in r],P); r1=Mx.rank()
    r2=nmod_mat(len(big),nF,[int(z) for r in big for z in r[nK:]],P).rank()
    # dim of K-projection of the nullspace = (tot-r1)-(nF-r2)
    return dict(nK=nK,cubic_null=nK-rk,susy=(tot-r1)-(nF-r2),rows=len(big),unknowns=tot)
