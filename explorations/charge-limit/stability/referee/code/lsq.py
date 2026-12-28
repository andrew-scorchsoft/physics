# smallest singular value of [ungauged equations ; gauge-condition terms] as a function of lambda
from ko import *
import scipy.sparse as sp
from scipy.linalg import lapack
class LS:
    def __init__(o,f,N,m,kw,gw=1.):
        d=dict(sym=1,cut=[8.,.4,1.]);d.update(kw);a=build(f,N,m,dict(d,gauge=1.));b=build(f,N,m,dict(d,gauge=0.));o.a,o.b=a,b
        # undo different row scalings: rescale both to the ungauged scaling via common max
        A=Op.mats(a);B=Op.mats(b);nf,M=a.nf,a.Ns*a.Nx;gs=lambda o:o.scr[[(o.names0 if m==0 else o.names).index(n) for n in o.names]].copy();sa,sb=gs(a),gs(b);sa[:,-a.Nx:]=1;sb[:,-a.Nx:]=1
        Ds=lambda s:sp.diags(1/s.reshape(nf,-1).T.ravel())
        A=[Ds(sa)@x for x in A];B=[Ds(sb)@x for x in B];sc=Ds(1/np.minimum(sa,sb))   # physical rows, then common scale
        w=np.gradient(a.sf)[1:];xf=a.xif;wx=np.gradient(xf)[1:];W=np.sqrt(np.repeat(w,a.Nx)*np.tile(np.abs(wx),a.Ns));W/=W.max();Wn=sp.diags(np.repeat(W,nf));o.W=np.repeat(W,nf)
        rp=np.array([a.rho**powr(n,m) for n in a.names]).T.ravel();o.rp=rp   # true components, not divided by powers of rho
        iD=sp.diags(1/(o.W));L=slice(0,(a.Ns-1)*a.Nx*nf)
        o.Bk=[(Wn@sc@x@iD).tocsr() for x in B];o.Gk=[(gw*Wn@sc@(x-y)@iD).tocsr() for x,y in zip(A,B)];o.nb=nf*a.Nx;o.n=o.nb*a.Ns
    def smin(o,lam,k=2,it=8):
        P=[x[0]+lam*x[1]+lam*lam*x[2] for x in (o.Bk,o.Gk)];A=sp.vstack(P).tocsr();N=(A.conj().T@A).tocoo();ku=(N.row-N.col).max();ab=np.zeros((ku+1,o.n),complex if np.iscomplexobj(A.data) else float,order='F');q=N.row>=N.col;ab[N.row[q]-N.col[q],N.col[q]]=N.data[q]
        f,s=(lapack.zpbtrf,lapack.zpbtrs) if np.iscomplexobj(ab) else (lapack.dpbtrf,lapack.dpbtrs);dmax=ab[0].max();ab[0]+=1e-15*dmax
        c,info=f(ab,lower=1,overwrite_ab=1)
        if info: return None,None
        x=np.random.default_rng(0).normal(size=(o.n,k))+0j*(1 if np.iscomplexobj(ab) else 0);x=x if np.iscomplexobj(ab) else x.real
        for i in range(it):
            x=np.linalg.qr(x)[0];y,_=s(c,x,lower=1);H=x.conj().T@y;x=y
        w=np.linalg.eigvalsh((H+H.conj().T)/2);x=np.linalg.qr(x)[0];Ax=A@x;U,S,Vh=np.linalg.svd(Ax,full_matrices=False);o.res=(np.linalg.norm(P[0]@x@Vh.conj().T,axis=0),np.linalg.norm(P[1]@x@Vh.conj().T,axis=0));o.x=x@Vh.conj().T;return S[::-1],1/np.sqrt(np.abs(w))
if __name__=='__main__': exec(sys.argv[1])
