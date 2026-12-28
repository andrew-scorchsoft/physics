from lin4 import *
import lin4, pickle, sys, time, json
import light
from light import Br, regrid, mk
from scipy.sparse.linalg import eigs, LinearOperator
SOL='./sol/'
class Op:
    """linear operator on the background U held on static-solver grid g"""
    def __init__(o,g,U,a,v=None):
        o.g,o.U,o.a=g,U,a; o.z=np.tile(g.z[1:],g.ny-2); v=np.moveaxis(g.jets(U)[:,1:-1,1:],3,1).reshape(6,7,-1) if v is None else v; o.R=np.repeat(g.R[1:-1],g.nt-1)
        o.B=bgjets(o.z,v,g.De); o.C,o.gi,_=coeffs(o.B,g.q,g.De*(g.De-3)); o.K={}
    def fields(o,m,sec):
        F=basis(m,o.g.De); return [i for i,f in enumerate(F) if sec=='all' or f[3]==(0 if sec=='even' else 1)]
    def kc(o,m,sec):
        if (m,sec) not in o.K:
            K,im=fieldcoeffs(o.C,o.gi,o.z,m,o.g.De,o.fields(m,sec)); assert im<1e-12
            F=basis(m,o.g.De); D=duals(m,o.z); W=[]
            for i in o.fields(m,sec):
                w=sum(D[i][c]*T(t).ev(o.z)*(.5 if c<10 else -1.) for c,t in F[i][1].items()); W.append(w.real)
            o.K[m,sec]=(K,np.array(W))
        return o.K[m,sec]
    def factor(o,m,sec,G=0.,lam=0.):
        g=o.g; K,W=o.kc(m,sec); n=K.shape[2]; GR=G*o.R; c=K[0]+(GR*K[1]+GR**2*K[2] if G else 0.)
        if lam: c=c.copy(); c[0,range(n),range(n)]-=lam*W
        ny,nt=g.ny-2,g.nt-1; c=c.reshape(6,n,n,ny,nt); nb=n*nt; I=np.eye(nt); Dz=g.Dz[1:,1:]; Dzz=g.Dzz[1:,1:]; h=4
        ed=list(range(0,ny,h))+[ny]; 
        if ed[-1]-ed[-2]<h: ed.pop(-2)
        nB=len(ed)-1; own=np.zeros(ny,int)
        for k in range(nB): own[ed[k]:ed[k+1]]=k
        F=[];X=None;sg=1; fl=lambda M:np.transpose(M,(0,2,1,3)).reshape(nb,nb)
        for k in range(nB):
            mm=(ed[k+1]-ed[k])*nb; D=np.zeros((mm,mm),order='F'); L=np.zeros((mm,(ed[k]-ed[k-1])*nb)) if k else None; Up=np.zeros((mm,(ed[k+2]-ed[k+1])*nb),order='F') if k<nB-1 else None
            for i in range(ed[k],ed[k+1]):
                lo,hi,c1,c2=g.st[i+1]; Cc=c[:,:,:,i]; r=(i-ed[k])*nb
                As=fl(Cc[2][:,:,:,None]*I+Cc[4][:,:,:,None]*Dz); Ass=fl(Cc[5][:,:,:,None]*I); A0=fl(Cc[0][:,:,:,None]*I+Cc[1][:,:,:,None]*Dz+Cc[3][:,:,:,None]*Dzz)
                for b in range(max(lo,1),min(hi,g.ny-2)+1):
                    Bk=c1[b-lo]*As+c2[b-lo]*Ass
                    if b==i+1: Bk=Bk+A0
                    j=b-1; ow=own[j]; q=(j-ed[ow])*nb; (D if ow==k else L if ow<k else Up)[r:r+nb,q:q+nb]=Bk
            if k: D-=L@X; X=None
            sc=1/np.abs(D).max(1); D*=sc[:,None]; lu=sl.lu_factor(D,overwrite_a=True,check_finite=False)
            sg*=np.prod(np.sign(np.diag(lu[0])))*(-1)**np.count_nonzero(lu[1]!=np.arange(mm))
            X=sl.lu_solve(lu,Up*sc[:,None],overwrite_b=True,check_finite=False) if k<nB-1 else None; F.append((lu,sc,L,X)) if getattr(o,'keep',True) else None
        o.sign=sg; o.shape=(ny,n,nt); return ed,nb,F
    def solve(o,fac,b):
        ed,nb,F=fac; Y=[]; b=b.reshape(ed[-1]*nb,-1)
        for k,(lu,sc,L,X) in enumerate(F):
            y=b[ed[k]*nb:ed[k+1]*nb].copy()
            if k: y-=L@Y[-1]
            Y.append(sl.lu_solve(lu,y*sc[:,None],check_finite=False))
        for k in range(len(F)-2,-1,-1): Y[k]=Y[k]-F[k][3]@Y[k+1]
        return np.concatenate(Y)
    def Wv(o,m,sec): K,W=o.kc(m,sec); n=W.shape[0]; ny,nt=o.g.ny-2,o.g.nt-1; return W.reshape(n,ny,nt).transpose(1,0,2).ravel()
    def low(o,m,sec='even',nev=5,G=0.,shift=0.,vec=False):
        """eigenvalues of  J x = lam W x nearest to shift"""
        f=o.factor(m,sec,G,shift); W=o.Wv(m,sec); N=len(W); s=o.sign; A=LinearOperator((N,N),matvec=lambda x:o.solve(f,W*x)[:,0]); rng=np.random.default_rng(0)
        w,V=eigs(A,k=nev,which='LM',tol=1e-7,v0=rng.normal(size=N)); l=shift+1/w; j=np.argsort(np.abs(l-shift)); return (l[j],s,V[:,j]) if vec else (l[j],s)
def loadsol(f,mode='a'):
    if '/' not in f: f=SOL+f
    b=Br.load(f,'tmp',mode); return b
def coarse(b,ny,nt,al=None):
    """re-solve on a chosen grid with the same clustering"""
    ok=b.regrid(ny,nt,al or b.g.al,b.g.par); return ok
