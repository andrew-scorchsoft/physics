"""U(N) D3 colours: which w^4 colour/spin structures are compatible with the 8 supercharges? (single-disk ones vs two-boundary ones)
w[x,i,u], wb[x,j,u].  Only the sectors involving w are extended to N flavours; c's and r's as in N=1."""
import numpy as np
from zm import *
from verifyA import coeffs,susy
tr=np.trace
W_=lambda w,wb:np.einsum('xju,cxy,yiu->cij',wb,tau,w)
M_=lambda w,wb:np.einsum('xiu,cxy,yiv->cuv',wb,tau,w)
def run(k,N,C=2.0,seed=5,ns=3):
    rng=np.random.default_rng(seed); ix=Idx(k); n=0; ix.off={}
    for nm,sh in [('lam',(2,4,k,k)),('th',(2,4,k,k)),('mu',(4,k,N)),('mub',(4,k,N))]:
        z=int(np.prod(sh)); ix.off[nm]=(n,z,sh); n+=z
    ix.n=n; c=coeffs(C,'susy'); r,f=susy(c,C); I=np.eye(k); IN=np.eye(N); I4=np.eye(4); I2=np.eye(2); rows=[]
    for _ in range(ns):
        g=lambda s:(rng.integers(-2,3,s)+1j*rng.integers(-2,3,s)).astype(complex)
        chi,a,_,_=rnd(k,rng,2); w=g((2,k,N)); wb=w.conj()
        ix1=Idx(k); K=structures(ix1,chi,a,np.zeros((2,k),complex),np.zeros((2,k),complex)); A=np.zeros((n,n),complex); m=2*8*k*k
        for q in ('ll','tt','a'): A[:m,:m]+=c[q]*anti(K[q])[:m,:m]
        def put(n1,n2,T):
            X=np.zeros((n,n),complex); X[ix.sl(n1),ix.sl(n2)]=T.reshape(ix.off[n1][1],ix.off[n2][1]); return anti(X)
        A+=c['m']*put('mub','mu',np.einsum('aAB,aji,uv->AjuBiv',Sig,chi,IN))
        A+=c['1']*put('mub','lam',np.einsum('yz,AB,ylu,jk->AjuzBkl',eh,I4,w,I)); A+=c['2']*put('mu','lam',np.einsum('zku,AB,li->AiuzBkl',wb,I4,I))
        # boson variations of w,wb
        Rw=np.zeros((8,2*k*N,n),complex); Rw[:,:,ix.sl('mu')]=r['w']*np.einsum('xy,AB,ij,uv->xAyiuBjv',I2,I4,I,IN).reshape(8,2*k*N,-1)
        Rb=np.zeros((8,2*k*N,n),complex); Rb[:,:,ix.sl('mub')]=r['wb']*np.einsum('yx,AB,ij,uv->xAyiuBjv',eh,I4,I,IN).reshape(8,2*k*N,-1)
        D=variations(ix1,r); Rc=np.zeros((8,6*k*k,n),complex); Rc[:,:,:m]=D['chi'][:,:,:m]; Ra=np.zeros((8,4*k*k,n),complex); Ra[:,:,:m]=D['a'][:,:,:m]
        # w^4 structures via B-tensors
        def V(w,wb):
            W0=np.einsum('xju,xiu->ij',wb,w); W=np.einsum('xju,cxy,yiu->cij',wb,tau,w); M0=np.einsum('xiu,xiv->uv',wb,w); M=np.einsum('xiu,cxy,yiv->cuv',wb,tau,w)
            return {'disk Tr_k W0^2':tr(W0@W0),'disk Tr_N M0^2':tr(M0@M0),
                    '2bdy (Tr W^c)^2':sum(tr(x)**2 for x in W),**({'2bdy (Tr W0)^2':tr(W0)**2} if N>1 else {})}
        names=list(V(w,wb))
        d=V(w,wb); assert abs(np.einsum('cij,cji',W_(w,wb),W_(w,wb))-(2*d['disk Tr_N M0^2']-d['disk Tr_k W0^2']))<1e-9       # Fierz, all N
        assert abs(np.einsum('cuv,cvu',M_(w,wb),M_(w,wb))-(2*d['disk Tr_k W0^2']-d['disk Tr_N M0^2']))<1e-9
        if N==1: assert abs(d['disk Tr_N M0^2']-tr(np.einsum('xju,xiu->ij',wb,w))**2)<1e-9                               # N=1: 'two-trace'=single disk
        if N==1: names=[q for q in names if q!='2bdy (Tr W^c)^2']
        G={q:[np.zeros(w.size,complex),np.zeros(w.size,complex)] for q in names}
        for t,b in enumerate((w,wb)):
            for i in range(b.size):
                o=b.flat[i]
                for h,cf in [(-2,1/12),(-1,-8/12),(1,8/12),(2,-1/12)]:
                    b.flat[i]=o+h; d=V(w,wb)
                    for q in names: G[q][t][i]+=cf*d[q]
                b.flat[i]=o
        cols=[(np.einsum('i,xiI->xI',G[q][0],Rw)+np.einsum('i,xiI->xI',G[q][1],Rb)).ravel() for q in names]
        W0=np.einsum('xju,xiu->ij',wb,w); W=np.einsum('xju,cxy,yiu->cij',wb,tau,w)
        def L(T): X=np.zeros((8,n),complex); X[:,ix.sl('lam')]=T.reshape(8,-1); return (X@A).ravel()
        sing=lambda Q:np.einsum('ij,xy,AB->xAyBij',Q,I2,I4); trip=lambda Q:np.einsum('cij,cyx,AB->xAyBij',Q,tau,I4)
        fn={'dlam W^c':trip(W),'dlam W0':sing(W0),'dlam TrW^c 1':trip(np.array([tr(x)*I for x in W])),'dlam TrW0 1':sing(tr(W0)*I)}
        # project on pure w^3 psi: dlam feeds also theta(a) and lam(chi) rows, which must vanish/cancel against [a,a],W cross term: keep all rows,
        # with the cross term W^c[a,a] and dlam [a,a] included
        E=np.zeros((3,k,k),complex)
        for cc in range(3):
            for p in range(4):
                for q in range(4):
                    sb=(sigb[p]@sig[q]-sigb[q]@sig[p])/2; E[cc]+=.5*tr(tau[cc].T@sb)*comm(a[p],a[q])
        T=W; ga=[]
        for p in range(4):
            gg=0
            for cc in range(3):
                for q in range(4):
                    sb=(sigb[p]@sig[q]-sigb[q]@sig[p])/2; gg=gg+tr(tau[cc].T@sb)*comm(a[q],T[cc])
            ga.append(gg)
        gw=np.einsum('xju,cxy,cji->yiu',wb,tau,E).ravel(); gb=np.einsum('cxy,yiu,cji->xju',tau,w,E).ravel()
        cols.append((np.einsum('i,xiI->xI',np.transpose(np.array(ga),(0,2,1)).reshape(-1),Ra)+np.einsum('i,xiI->xI',gw,Rw)+np.einsum('i,xiI->xI',gb,Rb)).ravel())
        names2=names+['Tr W^c E^c']
        # [a,a]^2 and dlam [a,a]
        g2=[sum(-0.0+2*2*comm(y,comm(x,y)) for y in a) for x in a]
        cols.append(np.einsum('i,xiI->xI',np.transpose(np.array(g2),(0,2,1)).reshape(-1),Ra).ravel()); names2.append('Tr[a,a]^2')
        for q in fn: cols.append(L(fn[q])); names2.append(q)
        cols.append(L(trip(E))); names2.append('dlam E^c')
        cc6=np.einsum('aij,ajk->ik',chi,chi)
        cols.append((np.einsum('i,xiI->xI',np.einsum('xiu,ij->xju',wb,cc6).ravel(),Rw)+np.einsum('i,xiI->xI',np.einsum('ij,xju->xiu',cc6,w).ravel(),Rb)
            +np.einsum('i,xiI->xI',np.array([(x@W0+W0@x).T for x in chi]).ravel(),Rc)).ravel()); names2.append('wb chi chi w')
        Fm=np.zeros((8,n),complex); Fm[:,ix.sl('mu')]=f['4']*np.einsum('aBA,yx,aij,yju->xABiu',Sib,eh,chi,w).reshape(8,-1); Fm[:,ix.sl('mub')]=f['5']*np.einsum('aBA,xju,aji->xABiu',Sib,wb,chi).reshape(8,-1)
        cols.append((Fm@A).ravel()); names2.append('dmu,dmub (tied)')
        rows.append((np.array(cols).T))
    M=np.concatenate(rows); 
    # chi-chi and theta-chi pieces omitted => drop rows/monomials: scale separation by chi->0 for those; here set via separate runs
    return M,names2
def null(M,names,tag):
    sc=np.linalg.norm(M,axis=0); sc[sc==0]=1; U,s,V=np.linalg.svd(M/sc,full_matrices=False); N=V[s<1e-9*s[0]].conj()/sc
    print(tag,'null dim',len(N),'gap',np.sort(s)[len(N)]/s[0])
    if len(N):
        order=[names.index(q) for q in (['Tr W^c E^c']+[q for q in names if q!='Tr W^c E^c'])]
        R=rref(N[:,order])
        for row in R: print('   ',{names[order[j]]:complex(np.round(x,5)) for j,x in enumerate(row) if abs(x)>1e-7})
if __name__=='__main__':
    # chi=0 suffices: all w^3, w a^2 and a^3 constraints; w^4 structures do not involve chi
    import zm
    _r=zm.rnd
    def rnd0(k,rng,hi=2):
        chi,a,w,wb=_r(k,rng,hi); return 0*chi,a,w,wb
    globals()['rnd']=rnd0
    for k,N in ((2,1),(3,1),(2,2),(3,2),(3,3)):
        M,nm=run(k,N); keep=[i for i,q in enumerate(nm) if q not in('wb chi chi w','dmu,dmub (tied)')]
        null(M[:,keep],[nm[i] for i in keep],f'k={k} N={N}')
