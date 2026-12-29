import os,sys
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np, ctypes, scipy.linalg as sl, time, json, importlib.util
V=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','v','')
spec=importlib.util.spec_from_file_location('svold',V+'sv.py'); old=importlib.util.module_from_spec(spec); spec.loader.exec_module(old)
from numpy.polynomial import legendre as lg
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'pt.so')); dp=np.ctypeslib.ndpointer(dtype=float,flags='C'); cd=ctypes.c_double
lib.evalj.argtypes=[ctypes.c_int,dp,dp,dp,ctypes.c_void_p,cd,cd,cd,dp,dp,dp]; lib.diags.argtypes=[ctypes.c_int,dp,dp,dp,ctypes.c_void_p,cd,cd,cd,dp,dp]
TERMS=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','field.json')))['terms_c_b_p']
class Disc(old.P2):
    """polar grid on the hyperbolic disc W=(zeta-z0)/(zeta+z0), zeta=z+ir. R=|W| finite difference (mirrored through R=0), c=cos(angle) Gauss-Legendre."""
    def __init__(o,nR=90,nc=24,z0=1.7,eps=.1,p=8,n=8.,Dl=8.,mk=2.):
        o.__dict__.update(nR=nR,nc=nc,z0=z0,eps=eps,p=p,n=n,Dl=Dl,mk=mk); o.ns,o.nw=nR,nc; o.c7=1.
        o.y,o.wt=lg.leggauss(nc); o.c=np.tanh(mk*o.y)/np.tanh(mk); gp=mk/np.cosh(mk*o.y)**2/np.tanh(mk); o.wt=o.wt*gp; o.wt*=2/o.wt.sum(); o.sg=np.sqrt(1-o.c**2); X=o.y[:,None]-o.y[None]+np.eye(nc); lc=np.log(np.abs(X)).sum(1); sg=np.prod(np.sign(X),1); b=sg*np.exp(lc-lc.max()); D=(b[:,None]/b[None])/X; np.fill_diagonal(D,0); np.fill_diagonal(D,-D.sum(1)); D=D/gp[:,None]; o.Dc=D; o.Dcc=D@D
        T=np.arcsinh(1/eps); h=T/(nR-.5); t=(np.arange(nR)+.5)*h; f=lambda t:(lambda u:1.35*u-.35*u**3)(eps*np.sinh(t)); o.R=f(t); o.R[-1]=1.; Re=np.r_[-o.R[:p][::-1],o.R]; D1,D2=old.fdmat(Re,p); D1,D2=D1[p:],D2[p:]
        o.D1,o.D2=D1[:,p:].copy(),D2[:,p:].copy(); o.M1,o.M2=np.zeros((nR,nR)),np.zeros((nR,nR)); o.M1[:,:p]=D1[:,:p][:,::-1]; o.M2[:,:p]=D2[:,:p][:,::-1]
        R=np.repeat(o.R,nc); c=np.tile(o.c,nR); s=np.tile(o.sg,nR); o.X,o.Y=R*c,R*s; o.ref=None
        N=len(R); M=np.zeros((N,6,6)); RX,RY=c,s; cX,cY=s*s/R,-c*s/R
        M[:,0,0]=1; M[:,1,1]=RX;M[:,1,2]=cX; M[:,2,1]=RY;M[:,2,2]=cY
        M[:,3,3]=RX*RX;M[:,3,4]=2*RX*cX;M[:,3,5]=cX*cX;M[:,3,1]=s*s/R;M[:,3,2]=-3*c*s*s/R**2
        M[:,4,3]=RX*RY;M[:,4,4]=RX*cY+RY*cX;M[:,4,5]=cX*cY;M[:,4,1]=-c*s/R;M[:,4,2]=s*(2*c*c-s*s)/R**2
        M[:,5,3]=RY*RY;M[:,5,4]=2*RY*cY;M[:,5,5]=cY*cY;M[:,5,1]=c*c/R;M[:,5,2]=c*(3*s*s-1)/R**2
        o.T=M.reshape(nR,nc,6,6); r2=z0**2*(1+o.c)/(1-o.c); o.prof=((1+r2)**(-n/2) if n>0 else sum(c*(1+r2/b**2)**(-pw/2) for c,b,pw in TERMS))/np.sqrt(2*(1-o.c)); o.rob=.5-Dl
        o.Bs=None
    def par(o): return dict(nR=o.nR,nc=o.nc,z0=o.z0,eps=o.eps,p=o.p,n=o.n,Dl=o.Dl,mk=o.mk)
    def rc(o,u):
        """(f,fR,fc,fRR,fRc,fcc)"""
        sh=(o.nR,-1); v=u[:,::-1]; uR=(o.D1@u.reshape(sh)+o.M1@v.reshape(sh)).reshape(u.shape); uRR=(o.D2@u.reshape(sh)+o.M2@v.reshape(sh)).reshape(u.shape); q=np.empty(u.shape+(6,))
        q[...,0]=u;q[...,1]=uR;q[...,2]=np.einsum('ij,kjl->kil',o.Dc,u);q[...,3]=uRR;q[...,4]=np.einsum('ij,kjl->kil',o.Dc,uR);q[...,5]=np.einsum('ij,kjl->kil',o.Dcc,u); return q
    def jets(o,u): return np.einsum('ijab,ijfb->ijfa',o.T,o.rc(u))
    def smooth(o,u):
        """reference metric: angle average, diagonal, so the gauge stays close to isotropic about the centre"""
        w=o.wt/2; v=np.zeros_like(u); a=u@np.eye(7); q1=np.einsum('k,ikf->if',w,u); v[:,:,0]=q1[:,0][:,None]; s=(q1[:,1]+q1[:,3]+q1[:,4])/3; v[:,:,1]=v[:,:,3]=v[:,:,4]=s[:,None]
        if o.rmix<1: v=o.rmix*v+(1-o.rmix)*o.refu
        return v
    rmix=1.; refu=None
    def om(o):
        w=np.ones((o.nR*o.nc,7)); w[:,2]=o.Y*(np.exp(-o.refu[...,1]).reshape(-1) if o.refu is not None else 1.); w[:,6]=o.c7; return w.reshape(-1)
    def setref(o,u,direct=False):
        if u is None: o.ref=None; o.refu=np.zeros((o.nR,o.nc,7)); return
        v=u if direct else o.smooth(u); o.refu=v; o.ref=np.ascontiguousarray(o.jets(v).reshape(-1,42)).copy()
    def pt(o,u,q2):
        N=o.nR*o.nc; R=np.empty((N,7)); J=np.empty((N,7,42)); Jq=np.empty((N,7)); q=np.ascontiguousarray(o.jets(u).reshape(-1,42))
        lib.evalj(N,q,o.X,o.Y,None if o.ref is None else o.ref.ctypes.data,q2,o.Dl,o.z0,R,J,Jq); J=np.einsum('ijefa,ijab->ijefb',J.reshape(o.nR,o.nc,7,7,6),o.T); return R.reshape(o.nR,o.nc,7),J,Jq.reshape(o.nR,o.nc,7)
    def bcres(o,u,a,r):
        r[-1,:,:5]=u[-1,:,:5]; r[-1,:,5]=u[-1,:,5]-a*o.prof; r[-1,:,6]=np.einsum('j,jk->k',o.D1[-1],u[:,:,6])-o.rob*u[-1,:,6]
    def resj(o,u,a,q2):
        r,J,Rq=o.pt(u,q2); o.bcres(u,a,r); Rq[-1]=0; Ra=np.zeros_like(r); Ra[-1,:,5]=-o.prof; return r,J,Ra,Rq
    def Jv(o,J,v):
        v=v.reshape(o.nR,o.nc,7); q=o.rc(v); r=np.einsum('swefk,swfk->swe',J,q); o.bcres(v,0.,r); return r.reshape(-1)
    def js(o,i):
        j=np.nonzero((o.D1[i]!=0)|(o.D2[i]!=0)|(o.M1[i]!=0)|(o.M2[i]!=0)|(np.arange(o.nR)==i))[0]; return np.arange(j[0],j[-1]+1)
    def row(o,Ji,i):
        n,nw=o.nR,o.nc; nb=7*nw; di=np.arange(nw); js=o.js(i)
        b0=np.einsum('wef,wv->wevf',Ji[...,2],o.Dc)+np.einsum('wef,wv->wevf',Ji[...,5],o.Dcc); b0[di,:,di,:]+=Ji[...,0]; b1=np.einsum('wef,wv->wevf',Ji[...,4],o.Dc); b1[di,:,di,:]+=Ji[...,1]; b3=np.zeros_like(b1); b3[di,:,di,:]=Ji[...,3]; B=np.zeros((len(js),nw,7,nw,7))
        for k,jj in enumerate(js):
            B[k]=o.D1[i,jj]*b1+o.D2[i,jj]*b3
            if o.M1[i,jj]!=0 or o.M2[i,jj]!=0: B[k]+=(o.M1[i,jj]*b1+o.M2[i,jj]*b3)[:,:,::-1]
        ki=i-js[0]; B[ki]+=b0
        if i==n-1:
            B[:]=0
            for w in range(nw):
                for k in range(6): B[ki,w,k,w,k]=1
                B[:,w,6,w,6]=o.D1[i,js]; B[ki,w,6,w,6]-=o.rob
        return js,B.reshape(len(js),nb,nb)
    def system(o,u,a,q2,hair=True):
        """rows are built one at a time inside factor, to save memory"""
        r,J,Ra,Rq=o.resj(u,a,q2); return J,r,Ra,Rq
    def factor(o,J):
        ns=o.ns; nb=7*o.nc; g=(o.p+2)//2; ng=max(1,ns//g); ed=[k*g for k in range(ng)]+[ns]; gi=np.zeros(ns,int)
        while min(o.js(i)[0] for i in range(ed[-2],ns))<ed[-3]: ed.pop(-2)
        ng=len(ed)-1
        for k in range(ng): gi[ed[k]:ed[k+1]]=k
        F=[]; X=None; sg=1.
        for k in range(ng):
            m=(ed[k+1]-ed[k])*nb; A=np.zeros((m,m),order='F'); C=np.zeros((m,(ed[k+2]-ed[k+1])*nb),order='F') if k<ng-1 else None; Lm=[]
            for i in range(ed[k],ed[k+1]):
                js,B=o.row(J[i],i); ri=(i-ed[k])*nb
                for t,j in enumerate(js):
                    if not B[t].any(): continue
                    kk=gi[j]; cj=(j-ed[kk])*nb
                    if kk==k-1: Lm.append((ri,cj,B[t].copy()))
                    else: {k:A,k+1:C}[kk][ri:ri+nb,cj:cj+nb]=B[t]
            if k:
                nzp,Xp=F[-1][3]; pos=np.full((ed[k]-ed[k-1])*nb,-1)
                # A here couples to group k; X of the previous group is stored on its nonzero columns nzp only
                T=np.zeros((m,len(nzp)),order='F')
                for ri,cj,b in Lm: T[ri:ri+nb]+=b@Xp[cj:cj+nb]
                A[:,nzp]-=T; del T
            sc=1/np.maximum(np.abs(A).max(1),1e-300); A*=sc[:,None]; lu=sl.lu_factor(A,overwrite_a=True,check_finite=False); sg*=np.prod(np.sign(np.diag(lu[0])))*(-1)**np.count_nonzero(lu[1]!=np.arange(m))
            if k<ng-1: nz=np.nonzero(np.abs(C).max(0)>0)[0]; C=np.asfortranarray(C[:,nz]*sc[:,None]); X=(nz,sl.lu_solve(lu,C,overwrite_b=True,check_finite=False)); C=None
            else: X=None
            F.append((lu,sc,Lm,X))
        o.detsign=sg; return ed,nb,F
    def solve(o,fac,b):
        ed,nb,F=fac; b=b.reshape(o.ns*nb,-1); Y=[]
        for k,(lu,sc,Lm,X) in enumerate(F):
            y=b[ed[k]*nb:ed[k+1]*nb].copy()
            for ri,cj,B in Lm: y[ri:ri+nb]-=B@Y[-1][cj:cj+nb]
            Y.append(sl.lu_solve(lu,y*sc[:,None],check_finite=False))
        for k in range(len(F)-2,-1,-1): nz,X=F[k][3]; Y[k]=Y[k]-X@Y[k+1][nz]
        return np.concatenate(Y)
    def diag(o,u,q2):
        N=o.nR*o.nc; R=np.empty((N,7)); dg=np.empty((N,12)); lib.diags(N,np.ascontiguousarray(o.jets(u).reshape(-1,42)),o.X,o.Y,None if o.ref is None else o.ref.ctypes.data,q2,o.Dl,o.z0,R,dg)
        nm=['xi2','K','F2','Ric','Ric2','phi','gtt','gss','gpp','gww','gsw','A']; d=dg.reshape(o.nR,o.nc,12); return {k:d[...,i] for i,k in enumerate(nm)}
    # physical sampling: returns lnQ1, frame matrix (zz, zr, rr) for dzeta, lnQ5, A_t, phi/z^Dl
    def sample(o,u,zeta):
        W=(zeta-o.z0)/(zeta+o.z0); R=np.abs(W); c=np.where(R>0,W.real/np.maximum(R,1e-300),0.); v=o.interp(u,R,c); X,Y=W.real,W.imag; S=(1-X)**2+Y**2
        al=np.angle(1/(zeta+o.z0)**2); Mw=(np.exp(v[:,1]),Y*v[:,2],np.exp(v[:,3])); M=rot(Mw,-al); return v[:,0],M,v[:,4],np.sqrt(S)*v[:,5],v[:,6]*S**(o.Dl-.5)*o.z0**(-o.Dl)
    def interp(o,u,R,c):
        from scipy.interpolate import make_interp_spline
        V=lg.legvander(o.y,o.nc-1); yc=np.arctanh(np.clip(c,-1,1)*np.tanh(o.mk))/o.mk; co=np.linalg.solve(V,u.transpose(1,0,2).reshape(o.nc,-1)).reshape(o.nc,o.nR,7).transpose(1,0,2); pa=(-1.)**np.arange(o.nc)
        k=8; ce=np.concatenate([co[:k][::-1]*pa[None,:,None],co]); T=np.arcsinh(o.R/o.eps); te=np.r_[-T[:k][::-1],T]; sp=make_interp_spline(te,ce,k=7); a=sp(np.minimum(np.arcsinh(R/o.eps),T[-1])); return np.einsum('ik,ikf->if',lg.legvander(yc,o.nc-1),a)
    def build(o,smp):
        z=o.z0*(1+(o.X+1j*o.Y))/(1-(o.X+1j*o.Y)); bd=np.arange(len(z))>=(o.nR-1)*o.nc; q1,M,q5,A,ph=smp(z); al=np.angle(1/(z+o.z0)**2); M=rot(M,al); u=np.zeros((len(z),7)); S=(1-o.X)**2+o.Y**2
        u[:,0]=q1;u[:,1]=np.log(M[0]);u[:,2]=M[1]/o.Y;u[:,3]=np.log(M[2]);u[:,4]=q5;u[:,5]=A/np.sqrt(S);u[:,6]=ph*S**(.5-o.Dl)*o.z0**o.Dl; u=u.reshape(o.nR,o.nc,7); u[-1,:,:5]=0; return u
def rot(M,al):
    a,b,d=M; c,s=np.cos(al),np.sin(al); return c*c*a-2*c*s*b+s*s*d, c*s*(a-d)+(c*c-s*s)*b, s*s*a+2*c*s*b+c*c*d
def sample_old(P,u):
    from scipy.interpolate import make_interp_spline
    ch=np.polynomial.chebyshev; Vm=ch.chebvander(2*P.x-1,P.nw-1); co=np.linalg.solve(Vm,u.transpose(1,0,2).reshape(P.nw,-1)).reshape(P.nw,P.ns,7).transpose(1,0,2); t=np.arcsinh((P.s-P.sc)/P.L); sp=make_interp_spline(t,co,k=7)
    def f(z):
        s=np.log(np.abs(z)); w=z.real/np.abs(z); w=np.clip(w,0,1); sq=np.clip(s,P.s[0],P.s[-1]); x=1-np.arcsinh((1-w)*np.sinh(P.kap))/P.kap; v=np.einsum('ik,ikf->if',ch.chebvander(2*x-1,P.nw-1),sp(np.arcsinh((sq-P.sc)/P.L)))
        si=np.sqrt(1-w*w); Q4=np.exp(v[:,3]); M=(np.exp(v[:,1])+si**2*v[:,2]**2*Q4,-si*v[:,2]*Q4,Q4); M=rot(M,np.angle(z)); h=v[:,5]*np.exp(np.minimum(s-P.s[0],0)-np.maximum(s-P.s[-1],0)); return v[:,0],M,v[:,4],h*np.exp(-s),v[:,6]*np.exp(old.lnP(P,sq)-P.Dl*sq)
    return f
def rep(P,u,a,q2,tag=''):
    d=P.diag(u,q2); K=d['K'][:-1]; i,j=np.unravel_index(K.argmax(),K.shape); W=(P.X+1j*P.Y).reshape(P.nR,P.nc)[:-1]; ph=np.abs(d['phi'][:-1]); k=np.unravel_index(ph.argmax(),ph.shape); lap=np.sqrt(-d['gtt'][:-1]); zz=(P.z0*(1+W)/(1-W)).real; m=np.unravel_index((lap*zz).argmin(),lap.shape)
    r=dict(a=a,q=np.sqrt(q2)/P.Dl,K=K.max(),RK=abs(W[i,j]),xi2=np.abs(d['xi2'][:-1]).max(),F2=-d['F2'][:-1].min(),phi=ph.max(),lapse=lap[m]*zz[m],lap0=lap[0].mean(),K0=K[0].mean(),phi0=ph[0].mean(),Rm=abs(W[m]),Wm=W[m].real,F20=-d['F2'][0].mean())
    print(tag+' a=%.6f q=%.5f K=%.6g (R=%.4f) K0=%.5g xi2=%.1e F2=%.5g phi=%.5f phi0=%.5f lapse=%.4g lap0=%.4g minat W=%.4f'%(a,r['q'],r['K'],r['RK'],r['K0'],r['xi2'],r['F2'],r['phi'],r['phi0'],r['lapse'],r['lap0'],r['Wm']),flush=True); return r
LU=old.LU
old.resj=lambda o,u,a,q2:o.resj(u,a,q2); old.Jv=lambda o,J,v:o.Jv(J,v); arck=old.arck; refac=old.refac; ksolve=old.ksolve
def newt(P,u,a,q2,L=None,tol=1e-8,itmax=12,verb=True,damp=.7):
    L=L or LU(); u=u.copy(); last=None
    for it in range(itmax):
        r,J,Ra,Rq=P.resj(u,a,q2)
        if L.fac is None or L.P!=id(P): refac(P,u,a,q2,L)
        x,k,ok=ksolve(P,J,-r,L,1e-3)
        if not ok or k>12: refac(P,u,a,q2,L); x,k,ok=ksolve(P,J,-r,L,1e-3)
        m=(np.abs(x)*P.om()/(1+np.abs(u.reshape(-1))*P.om())).max(); 
        if verb: print('   nt',it,'%.2e'%m,k,flush=True)
        if not np.isfinite(m): return u,False
        u+=min(1,damp/m)*x.reshape(u.shape)
        if m<tol or (last is not None and m<1e-6 and m>.2*last): return u,True
        last=m
    return u,False
