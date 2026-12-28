# second discretisation: the same linear problem on the independent solver's polar grid centred on the star (coordinates X,Y of the hyperbolic disc)
import os,sys; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'disc'))
import numpy as np, scipy.linalg as sl, time, json
from lin4 import SY,chris,E4,coeffs,pack
import disc
from disc import Disc,old
from scipy.sparse.linalg import eigs,LinearOperator
CD='./d/'
def load(f):
    z=np.load(f if f.startswith('/') else CD+f); P=Disc(**eval(str(z['par'][0]),{'np':np})); P.c7=float(z['c7']); P.setref(z['refu'],direct=True); return P,z['u'],float(z['a']),float(z['q2'])
# jets: arrays (6,M) = f,fX,fY,fXX,fXY,fYY
def mul(a,c): return np.array([a[0]*c[0],a[1]*c[0]+a[0]*c[1],a[2]*c[0]+a[0]*c[2],a[3]*c[0]+2*a[1]*c[1]+a[0]*c[3],a[4]*c[0]+a[1]*c[2]+a[2]*c[1]+a[0]*c[4],a[5]*c[0]+2*a[2]*c[2]+a[0]*c[5]])
def fun(a,f,f1,f2): return np.array([f,f1*a[1],f1*a[2],f1*a[3]+f2*a[1]**2,f1*a[4]+f2*a[1]*a[2],f1*a[5]+f2*a[2]**2])
def pw(a,p): return fun(a,a[0]**p,p*a[0]**(p-1.),p*(p-1)*a[0]**(p-2.))
def ex(a): E=np.exp(a[0]); return fun(a,E,E,E)
class DOp:
    def __init__(o,P,u,q2,a=0.):
        o.P=P; n=(P.nR-1)*P.nc; X,Y=P.X[:n],P.Y[:n]; I=1+0*X; O=0*X; o.X,o.Y,o.a,o.u,o.De=X,Y,a,u,P.Dl; o.q=np.sqrt(q2)
        D=np.array([1-X*X-Y*Y,-2*X,-2*Y,-2*I,O,-2*I]); S=np.array([(1-X)**2+Y*Y,-2*(1-X),2*Y,2*I,O,2*I]); o.Yj=np.array([Y,O,I,O,O,O]); o.D,o.S=D,S; De=P.Dl
        o.z=P.z0*D[0]/S[0]; itz=mul(pw(S,2),pw(D,-2))/P.z0**2; c=4*pw(D,-2); o.itz,o.c=itz,c; o.hA=pw(S,.5)
        q=np.moveaxis(P.jets(u),(2,3),(0,1)).reshape(7,6,-1)[...,:n]
        G={(0,0):-mul(itz,ex(q[0])),(1,1):mul(c,ex(q[1])),(1,2):mul(c,mul(o.Yj,q[2])),(2,2):mul(c,ex(q[3])),(3,3):mul(c,mul(mul(o.Yj,o.Yj),ex(q[4])))}
        M=n; g=np.zeros((4,4,M));dg=np.zeros((4,4,4,M));dd=np.zeros((4,4,4,4,M))
        def D12(j): d1=np.zeros((4,M));d2=np.zeros((4,4,M)); d1[1],d1[2]=j[1],j[2]; d2[1,1],d2[2,2]=j[3],j[5]; d2[1,2]=d2[2,1]=j[4]; return d1,d2
        for (a_,b_),j in G.items():
            d1,d2=D12(j)
            for i,k in {(a_,b_),(b_,a_)}: g[i,k]=j[0];dg[i,k]=d1;dd[i,k]=d2
        A=np.zeros((4,M));dA=np.zeros((4,4,M));ddA=np.zeros((4,4,4,M)); j=mul(o.hA,q[5]); A[0]=j[0]; dA[0],ddA[0]=D12(j)
        o.P0=mul(pw(D,De-1.),pw(S,-.5)); j=mul(mul(o.P0,D),q[6]); dr,ddr=D12(j); Z=np.zeros(M); o.phi=j[0]
        o.B=dict(g=g,dg=dg,dd=dd,A=A,dA=dA,ddA=ddA,r=j[0],dr=dr,ddr=ddr,i=Z,di=0*dr,ddi=0*ddr); o.C,o.gi,_=coeffs(o.B,o.q,De*(De-3)); o.K={}
    def residual(o):
        _,Gb,dGb,_=chris(o.B['g'],o.B['dg'],o.B['dd']); e=E4(o.B,Gb,dGb,o.q,o.De*(o.De-3)); s=np.sqrt(np.abs(np.array([o.B['g'][k,k] for k in range(4)]))); return np.abs(np.einsum('abm,am,bm->abm',e[0],1/s,1/s)).max((0,1)),np.abs(e[2])
    def basis(o,m):
        """fields: name, {comp: complex jet}, parity, dual row"""
        Y=o.Yj; one=np.zeros_like(Y); one[0]=1; r0=mul(pw(o.S,1),pw(o.D,-1))/o.P.z0  # 1/z
        f0={0:r0}; f1={1:2*pw(o.D,-1)}; Sp={2:2*pw(o.D,-1)+0j,3:2j*mul(Y,pw(o.D,-1))}; Sm={k:v.conj() for k,v in Sp.items()}; po=lambda w:one if w==0 else pw(Y,float(w))
        def two(a,b,w,s=1.):
            r={}
            for i,x in a.items():
                for j,y in b.items():
                    k=SY.index((min(i,j),max(i,j))); t=mul(mul(x,y),po(w))*(1. if i==j else .5)*s; r[k]=r.get(k,0)+t
            return r
        add=lambda x,y:{k:x.get(k,0)+y.get(k,0) for k in set(x)|set(y)}
        o1=lambda a,w,h:{10+i:mul(mul(x,h),po(w)) for i,x in a.items()}
        d=o.D; E0={0:one};E1={1:one};T2={2:one+0j,3:1j*Y};Tm={2:one+0j,3:-1j*Y}
        # duals
        i0,i1=1/r0[0],o.D[0]/2; v0={0:i0};v1={1:i1};Vp={2:.5*i1,3:-.5j*i1/Y[0]};Vm={2:.5*i1,3:.5j*i1/Y[0]}; M=len(o.X)
        def rw2(a,b):
            W=np.zeros((16,M),complex)
            for i,c in a.items():
                for j,e in b.items(): W[SY.index((min(i,j),max(i,j)))]+=c*e
            return W
        def rw1(a,h):
            W=np.zeros((16,M),complex)
            for i,c in a.items(): W[10+i]+=c*h
            return W
        def sc(k): W=np.zeros((16,M),complex); W[k]=o.D[0]**0/o.P0[0]; return W
        s0=1/(o.hA[0]*i0); am=abs(m)
        ps=lambda w,k:{k:mul(o.P0,po(w))}
        if m==0: F=[('tt',two(f0,f0,0),0,rw2(v0,v0)),('XX',two(f1,f1,0),0,rw2(v1,v1)),('XY',add(two(f1,Sp,1),two(f1,Sm,1)),0,rw2(v1,Vp)+rw2(v1,Vm)),('D',add(two(Sp,Sp,2),two(Sm,Sm,2)),0,rw2(Vp,Vp)+rw2(Vm,Vm)),('T',two(Sp,Sm,0),0,rw2(Vp,Vm)),
              ('At',o1(E0,0,o.hA),0,rw1(v0,s0)),('pr',ps(0,14),0,sc(14)),('tX',two(f0,f1,0),1,rw2(v0,v1)),('tY',add(two(f0,Sp,1),two(f0,Sm,1)),1,rw2(v0,Vp)+rw2(v0,Vm)),('AX',o1(E1,0,one),1,rw1(v1,1/i1)),('AY',add(o1(T2,1,one),o1(Tm,1,one)),1,(rw1(Vp,1/i1)+rw1(Vm,1/i1))),('pi',ps(0,15),1,sc(15))]
        else:
            p1,p2,p3,p4=abs(m-1),abs(m+1),abs(m-2),abs(m+2)
            F=[('tt',two(f0,f0,am),0,rw2(v0,v0)),('XX',two(f1,f1,am),0,rw2(v1,v1)),('X+',two(f1,Sp,p1),0,rw2(v1,Vp)),('X-',two(f1,Sm,p2),0,rw2(v1,Vm)),('++',two(Sp,Sp,p3),0,rw2(Vp,Vp)),('+-',two(Sp,Sm,am),0,rw2(Vp,Vm)),('--',two(Sm,Sm,p4),0,rw2(Vm,Vm)),('At',o1(E0,am,o.hA),0,rw1(v0,s0)),('pr',ps(am,14),0,sc(14)),
               ('tX',two(f0,f1,am),1,rw2(v0,v1)),('t+',two(f0,Sp,p1),1,rw2(v0,Vp)),('t-',two(f0,Sm,p2),1,rw2(v0,Vm)),('AX',o1(E1,am,one),1,rw1(v1,1/i1)),('A+',o1(T2,p1,one),1,rw1(Vp,1/i1)),('A-',o1(Tm,p2,one),1,rw1(Vm,1/i1)),('pi',ps(am,15),1,sc(15))]
        return F
    def kc(o,m,sec):
        if (m,sec) in o.K: return o.K[m,sec]
        F=[f for f in o.basis(m) if sec=='all' or f[2]==(0 if sec=='even' else 1)]; n=len(F); M=len(o.X); C,g=o.C,o.gi; K=np.zeros((3,6,n,n,M),complex); pf=np.r_[-.5*np.ones(10),np.ones(6)]; im=1j*m
        for jf,(nm,comp,_,_) in enumerate(F):
            Z=np.zeros((3,6,16,M),complex)
            for c,p in comp.items():
                p=np.asarray(p); C0,Ct,CX,CY,Cp=[C[:,c,k] for k in range(5)]
                Z[0,0]+=C0*p[0]+CX*p[1]+CY*p[2]+Cp*im*p[0]; Z[0,1]+=CX*p[0]; Z[0,2]+=CY*p[0]; Z[1,0]+=Ct*p[0]
                Z[2,0,c]+=pf[c]*g[0,0]*p[0]; Z[0,0,c]+=pf[c]*(g[1,1]*p[3]+2*g[1,2]*p[4]+g[2,2]*p[5]-g[3,3]*m*m*p[0]); Z[0,1,c]+=2*pf[c]*(g[1,1]*p[1]+g[1,2]*p[2]); Z[0,2,c]+=2*pf[c]*(g[1,2]*p[1]+g[2,2]*p[2])
                Z[0,3,c]+=pf[c]*g[1,1]*p[0]; Z[0,4,c]+=2*pf[c]*g[1,2]*p[0]; Z[0,5,c]+=pf[c]*g[2,2]*p[0]
            for je in range(n): K[:,:,je,jf]=np.einsum('cm,gkcm->gkm',F[je][3],Z)
        r=np.abs(K.imag).max()/np.abs(K).max(); assert r<1e-9,r
        P=o.P; T=P.T[:P.nR-1].reshape(-1,6,6); K=np.einsum('gkefm,mkl->glefm',K.real,T)
        W=np.array([sum((f[3][c]*np.asarray(p)[0]*(.5 if c<10 else -1.)) for c,p in f[1].items()).real for f in F]); o.K[m,sec]=(K,W,[f[0] for f in F]); return o.K[m,sec]
    keep=True
    def factor(o,m,sec,G=0.,lam=0.):
        P=o.P; K,W,_=o.kc(m,sec); n=K.shape[2]; nw=P.nc; c=K[0]+(G*K[1]+G*G*K[2] if G else 0.); 
        if lam: c=c.copy(); c[0,range(n),range(n)]-=lam*W
        N=P.nR-1; c=c.reshape(6,n,n,N,nw); nb=n*nw; di=np.arange(nw); rows=[]
        for i in range(N):
            J=np.moveaxis(c[:,:,:,i],3,1)  # k,w,e,f
            j=np.nonzero((P.D1[i]!=0)|(P.D2[i]!=0)|(P.M1[i]!=0)|(P.M2[i]!=0)|(np.arange(P.nR)==i))[0]; js=np.arange(j[0],min(j[-1],N-1)+1)
            b0=np.einsum('wef,wv->wevf',J[2],P.Dc)+np.einsum('wef,wv->wevf',J[5],P.Dcc); b0[di,:,di,:]+=J[0]; b1=np.einsum('wef,wv->wevf',J[4],P.Dc); b1[di,:,di,:]+=J[1]; b3=np.zeros_like(b1); b3[di,:,di,:]=J[3]; B=np.zeros((len(js),nw,n,nw,n))
            for k,jj in enumerate(js):
                B[k]=P.D1[i,jj]*b1+P.D2[i,jj]*b3
                if P.M1[i,jj]!=0 or P.M2[i,jj]!=0: B[k]+=(P.M1[i,jj]*b1+P.M2[i,jj]*b3)[:,:,::-1]
            B[i-js[0]]+=b0; rows.append((js,B.reshape(len(js),nb,nb)))
        class Q: pass
        q=Q(); q.ns,q.p=N,P.p; f=(Disc.factor if o.keep else lean)(q,rows); o.sign=int(q.detsign); o.n=n; return f
    def solve(o,f,b): return old.P2.solve(o,f,b.reshape(-1,1))[:,0] if False else _solve(f,b)
    def Wv(o,m,sec): K,W,_=o.kc(m,sec); n=len(W); return W.reshape(n,-1,o.P.nc).transpose(1,2,0).ravel()
    def low(o,m,sec='even',nev=6,G=0.,shift=0.,vec=False):
        f=o.factor(m,sec,G,shift); s=o.sign; W=o.Wv(m,sec); N=len(W); A=LinearOperator((N,N),matvec=lambda x:_solve(f,W*x.ravel())); w,V=eigs(A,k=nev,which='LM',tol=1e-7,v0=np.random.default_rng(0).normal(size=N)); l=shift+1/w; j=np.argsort(np.abs(l-shift)); o.fac=f
        return (l[j],s,V[:,j]) if vec else (l[j],s)
    def rcf(o,x):
        n=o.n; Pp=o.P; y=np.zeros((Pp.nR,Pp.nc,n)); y[:-1]=x.reshape(Pp.nR-1,Pp.nc,n); return Pp.rc(y)
    def resp(o):
        """dQ/domega at fixed edge profile"""
        P=o.P; K,W,nm=o.kc(0,'even'); f=o.factor(0,'even'); iA=nm.index('At'); D=[x[3] for x in o.basis(0) if x[2]==0]; rhs=-np.array([np.einsum('cm,cm->m',d,o.C[:,10,0]).real for d in D]).T.ravel(); x=_solve(f,rhs); y=np.zeros((P.nR,P.nc,len(nm))); y[:-1]=x.reshape(P.nR-1,P.nc,-1)
        uR=P.D1[-1]@y[:,:,iA]; c=P.c; S=2*(1-c); dz=np.sqrt(S)*uR*(-S/(2*P.z0)); return float(-(P.wt*P.z0**2/(1-c)**2*dz).sum()/o.q)
def lean(o,rows):
    """Disc.factor but keeping only what the sign needs, and freeing the rows as it goes"""
    ns=o.ns; nb=rows[0][1].shape[1]; g=(o.p+2)//2; ng=max(1,ns//g); ed=[k*g for k in range(ng)]+[ns]
    while min(rows[i][0][0] for i in range(ed[-2],ns))<ed[-3]: ed.pop(-2)
    ng=len(ed)-1; gi=np.zeros(ns,int); X=None; sg=1.
    for k in range(ng): gi[ed[k]:ed[k+1]]=k
    for k in range(ng):
        m=(ed[k+1]-ed[k])*nb; A=np.zeros((m,m),order='F'); C=np.zeros((m,(ed[k+2]-ed[k+1])*nb),order='F') if k<ng-1 else None; Lm=np.zeros((m,(ed[k]-ed[k-1])*nb),order='F') if k else None
        for i in range(ed[k],ed[k+1]):
            js,B=rows[i]; ri=(i-ed[k])*nb
            for t,j in enumerate(js):
                if not B[t].any(): continue
                kk=gi[j]; T={k:A,k-1:Lm,k+1:C}[kk]; cj=(j-ed[kk])*nb; T[ri:ri+nb,cj:cj+nb]=B[t]
            rows[i]=None
        if k: nz=np.nonzero(np.abs(Lm).max(0)>0)[0]; A-=Lm[:,nz]@X[nz]
        sc=1/np.maximum(np.abs(A).max(1),1e-300); A*=sc[:,None]; lu=sl.lu_factor(A,overwrite_a=True,check_finite=False); sg*=np.prod(np.sign(np.diag(lu[0])))*(-1)**np.count_nonzero(lu[1]!=np.arange(m))
        X=sl.lu_solve(lu,C*sc[:,None],overwrite_b=True,check_finite=False) if k<ng-1 else None
    o.detsign=sg; return None
class _N: pass
def _solve(fac,b): q=_N(); q.ns=fac[0][-1]; return Disc.solve(q,fac,b.reshape(-1,1)).ravel()
def ads(P,q2): return DOp(P,np.zeros((P.nR,P.nc,7)),q2)
