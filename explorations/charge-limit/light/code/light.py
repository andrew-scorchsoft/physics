# continuation in a (fixed q) or in q (fixed a) for the Delta=2 hairy branch. lam = a, or lam = SQ*q/De
import os; os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
from g3 import prefold, eqsG
import sys,time,pickle,json; from hair import *; import fd2
SQ=100.
class G(G3):
    mode='a'; a0=0.
    def setmu(s,spec):
        s.prof=profof(spec)
        with np.errstate(all='ignore'): s.mu=np.where(np.isinf(s.R),0,s.R*s.prof(np.where(np.isinf(s.R),1,s.R)))
        L=[[1.,1.,spec]] if not isinstance(spec,(list,tuple)) else spec; s.mu[-1]=sum(t[0]*t[1] for t in L if t[2]==1); s.ir=bool(any(t[2]==1 for t in L))
    ir=False
    def F(s,U,a,jac=False):
        o=G3.F(s,U,a,jac)
        if not s.ir: return o
        # edge field falling as 1/r: at R=infinity impose the equations themselves (s-derivatives vanish there) instead of pure AdS
        R=o[0]; z=s.z[1:]; P=prefold(z,s.De); pick=lambda W:np.moveaxis(s.jets(W)[:,-1:,1:],3,1).reshape(6,nf,-1)[[0,2,1,5,4,3]]
        if s.Ur is None: ref=None
        else:
            w=pick(s.Ur); w[:,5:]=0; _,d=eqsG(P,w,s.q,s.De,None); ref=(d['G'],d['dG'])
        if ref is None:
            w=pick(s.ads()); _,d=eqsG(P,w,s.q,s.De,None); ref=(d['G'],d['dG'])
        v=pick(U); F0,d=eqsG(P,v,s.q,s.De,ref); R[-1,1:]=F0.T
        s.irxi=np.abs(d['xi2']).max()
        if not jac: return o
        M=v.shape[2]; c=np.zeros((6,nf,nf,M)); h=1e-30; gi=d['gi']; pn=[-.5]*5+[1.,1.]
        for e in range(nf): c[3,e,e]=pn[e]*gi[2,2]; c[5,e,e]=pn[e]*gi[1,1]; c[4,e,e]=2*pn[e]*gi[1,2]
        vc=v.astype(complex)
        for k,ko in ((0,0),(1,2),(2,1)):
            for f in range(nf): vc[k,f]+=1j*h; c[ko,:,f]=eqsG(P,vc,s.q,s.De,ref)[0].imag/h; vc[k,f]-=1j*h
        return R,o[1],np.concatenate([o[2],c.reshape(6,nf,nf,1,s.nt-1)],3)
    def rowblocks(s,c,i):
        if not(s.ir and i==s.ny-1): return G3.rowblocks(s,c,i)
        nb=s.nt*nf; I1=np.eye(s.nt)[1:]; C=c[:,:,:,-1]; M=C[0][:,:,:,None]*I1+C[1][:,:,:,None]*s.Dz[1:]+C[3][:,:,:,None]*s.Dzz[1:]
        B=np.zeros((nb,nb)); B[nf:]=np.transpose(M,(2,0,3,1)).reshape(nb-nf,nb); B[:nf,:nf]=np.eye(nf); return [(i,B)]
    def getlam(s,a): return a if s.mode=='a' else SQ*s.q/s.De
    def lin(s,U,a,rhs=()):
        """R and solutions of J X=[-R,-dF/dlam]"""
        R,d,c=s.F(U,a,True); Fa=np.zeros(s.shape)
        if s.mode=='a': T=s.dbc(1.)-s.dbc(0.); Fa[0]=-T[0];Fa[-1]=0 if s.ir else -T[-1];Fa[:,0]=-T[:,0]
        else:
            q=s.q; e=1e-5; s.q=q+e; Fp=s.F(U,a)[0]; s.q=q-e; Fm=s.F(U,a)[0]; s.q=q; Fa=(Fp-Fm)/(2*e)*s.De/SQ   # F is quadratic in q, so the central difference is exact up to rounding
        X=s.btsolve(c,np.stack([-R.ravel(),-Fa.ravel()],1)); return R,[X[:,k].reshape(s.shape) for k in range(2)]
    def solve(s,U,lam,con=None,itmax=10,tol=1e-8,cap=.5,verb=0):
        """con=(w,alpha,val): <w,U>+alpha*lam=val with lam free. returns U,lam"""
        U=U.copy(); sts=[]
        for it in range(itmax):
            if s.mode=='a': a=lam
            else: a=s.a0; s.q=lam*s.De/SQ
            R,X=s.lin(U,a)
            if con is None: dU=X[0]; dl=0.
            else: w,al,val=con; dl=(val-(w*U).sum()-al*lam-(w*X[0]).sum())/((w*X[1]).sum()+al); dU=X[0]+dl*X[1]
            st=max(rel(dU,U),abs(dl),.5*np.abs(dU[...,LG]/U[...,LG]).max()); 
            if verb: print('   it %d st %.2e res %.2e lam %.6f'%(it,st,np.abs(R).max(),lam),flush=True)
            if not np.isfinite(st) or st>50: print('   fail big',np.round(sts,3),st); return None
            f=min(1,cap/st); U=ladd(U,f*dU); lam+=f*dl; sts.append(st)
            if len(sts)>4 and st>.9*sts[-3] and st>1e-3: print('   fail stall',np.round(sts,3),st); return None
            if st<tol or (it>0 and st<1e-5 and st<.02*sts[-2]) or (it>1 and st<1e-6 and st>.2*sts[-2]):
                s.T=X[1]; s.its=it+1
                if s.mode=='q': s.q=lam*s.De/SQ
                return U,lam
        print('   fail itmax',['%.1e'%x for x in sts]); return None
WF=np.array([0,0,0,0,0,0,1e4])   # arclength weights per field
LG=[0,1,2,4]
PIN=[False]
def psolve(h,V,lam,itmax=9,verb=0):
    """re-solve after a change of grid or reference. With PIN the peak scalar is held and q floats, which stays well posed at a fold"""
    if not PIN[0]: return h.solve(V,lam,itmax=itmax,verb=verb)
    A=np.abs(V[...,6]); j=np.unravel_index(A.argmax(),A.shape); W=np.zeros(V.shape); W[j[0],j[1],6]=1.; return h.solve(V,lam,con=(W,0.,V[j[0],j[1],6]),itmax=itmax,verb=verb)
def lpr(g,U,keep=.7):
    """angular low-pass that keeps Q2=Q4 on the axis (no conical defect in the reference metric)"""
    sn2=(1-g.z**2)[None]; W=U.copy(); W[...,2]=(U[...,2]-U[...,4])/sn2; W=lowpass(g,W,keep); W[...,2]=W[...,4]+sn2*W[...,2]; W[:,0]=U[:,0]; return W
def rel(dU,U):
    from scipy.ndimage import maximum_filter1d as mf
    D=1+np.abs(U); q=mf(np.abs(U[...,3]).max(1),9); D[...,3]=np.maximum(D[...,3],1+q[:,None]); return (np.abs(dU)/D).max()
def ladd(U,D):
    V=U+D; P=U[...,LG]; V[...,LG]=P*np.exp(np.clip(D[...,LG]/P,-1.,1.)); return V
def tolog(U,T): W=T.copy(); W[...,LG]=T[...,LG]/U[...,LG]; return W
def pred(U,T,C,h):
    D=h*tolog(U,T)+(.5*h*h*C if C is not None else 0); V=U+D; V[...,LG]=U[...,LG]*np.exp(np.clip(D[...,LG],-1.,1.)); return V
def ip(A,B): return (A*B*WF).sum()
NN=json.loads(os.environ.get('NPROF','8'))   # a number n, or a list of [c,b,n] / [c,b,n,k] terms c (1+(r/b)^2k)^(-n/2k)
def profof(n):
    if not isinstance(n,(list,tuple)): return lambda R:(1+R*R)**(-n/2)
    def f(R):
        S=0.
        for t in n:
            k=t[3] if len(t)>3 else 1; x=np.log(R/t[1]+1e-300)*2*k; S=S+t[0]*np.exp(-t[2]/(2*k)*np.logaddexp(0,x))
        return S
    return f
_dum=0   # edge field mu=a(1+r^2)^(-NPROF/2); one value per process
YEND=float(os.environ.get('YEND','1'))   # clustering of radial nodes at both ends
def mk(ny,nt,al,par,De=2.,q=2.,n=None):
    n=NN if n is None else n
    prof=profof(n); g=G(nt,ygrid(ny,*par,end=YEND),De,q,al,prof=prof); g.setmu(n); g.par=tuple(par); return g
def signs(b):
    """most negative value of the scalar relative to its maximum (0 when there is no node)"""
    P=b.U[1:-1,1:,6]; return float(max(0.,-P.min())/np.abs(P).max())
class Br:
    def __init__(b,g,U,a,name): b.g,b.U,b.a,b.name=g,U,a,name; b.tan=None; b.cur=None; b.k=0; b.d=None; g.a0=a
    @staticmethod
    def load(f,name,mode='a'):
        global NN
        d=pickle.load(open(f,'rb')); NN=d.get('n',8.); par=d.get('par',(.6,.2,2.5)); g=mk(10,d['nt'],d['al'],par,d['De'],d['q']); y=d['y']; prof=g.prof
        g=G(d['nt'],y,d['De'],d['q'],d['al'],prof=prof); g.setmu(NN); g.par=par; g.setref(d.get('Ur')); 
        b=Br(g,d['U'],d['a'],name); g.mode=mode; p0=d.get('pw',1.)
        if p0!=g.pw: g.__dict__.update(pw=p0,R=fd2.Rof(y,p0)); b.oldmap=True   # caller must regrid before solving
        return b
    def save(b,t): pickle.dump(dict(U=b.U,a=b.a,y=b.g.y,nt=b.g.nt,al=b.g.al,De=b.g.De,q=b.g.q,Ur=b.g.Ur,par=b.g.par,d=b.d,mode=b.g.mode,n=NN,pw=b.g.pw),open('sol/%s_%s.pkl'%(b.name,t),'wb'))
    def lam(b): return b.g.getlam(b.a)
    def setlam(b,l):
        if b.g.mode=='a': b.a=l
        else: b.g.q=l*b.g.De/SQ
    def nn(b): return b.g.ny*b.g.nt/8.
    def tangent(b,sgn=None):
        R,X=b.g.lin(b.U,b.a); T=X[1]; nn=b.nn(); nr=np.sqrt(ip(T,T)/nn+1); old=b.tan; b.tan=(T/nr,1/nr)
        if sgn is not None:
            if sgn<0: b.tan=(-b.tan[0],-b.tan[1])
        elif old is not None and (old[0].shape==T.shape) and ip(old[0],b.tan[0])/nn+old[1]*b.tan[1]<0: b.tan=(-b.tan[0],-b.tan[1])
    def step(b,h,itmax=8):
        g=b.g; nn=b.nn(); tU,tl=b.tan; l0=b.lam(); q0=g.q; val=(ip(tU,b.U)/nn+tl*l0)+h
        try: r=g.solve(pred(b.U,tU,b.cur,h),l0+h*tl,con=(tU*WF/nn,tl,val),itmax=itmax)
        except Exception as e: print('exc',e); r=None
        if r is None or r[0][...,[0,1,2,4]].min()<=0: g.q=q0; return False
        V,l=r; dU=V-b.U; dl=l-l0; T=g.T; nt=np.sqrt(ip(T,T)/nn+1); sg=np.sign(ip(T,dU)/nn+dl); b.cur=(tolog(V,sg*T/nt)-tolog(b.U,tU))/h; b.tan=(sg*T/nt,sg/nt); b.U=V; b.setlam(l); b.k+=1; return True
    def rec(b,extra=''):
        g=b.g; d=g.diag(b.U,b.a); A=g.ax(b.U)[1:-1]; y=g.y[1:-1]
        j=np.abs(A[:,6]).argmax(); jj=slice(max(j-2,0),j+3); p=np.polyfit(y[jj]-y[j],A[jj,6],min(4,len(y[jj])-1)); t=np.linspace((y[jj]-y[j])[0],(y[jj]-y[j])[-1],401); d['Phimax']=np.polyval(p,t).max()
        _,dd=g.F(b.U,b.a); x2=np.abs(dd['xi2']).reshape(g.ny-2,g.nt-1); d['xi2b']=x2[:,g.th[1:]>.012].max(); d['xi2b_rel']=np.sqrt(d['xi2b'])/d['Kmax']**.25; d.update(a=b.a,rq=g.q/g.De,k=b.k,ny=g.ny,nt=g.nt,al=g.al,par=[float(x) for x in g.par],tl=float(b.tan[1]) if b.tan else 0.,mode=g.mode,h=extra,n=NN,nodes=signs(b),src=float(np.abs(b.U[:,0,6]).max())); d={k:(float(v) if isinstance(v,(np.floating,)) else v) for k,v in d.items()}
        open(b.name+'.jl','a').write(json.dumps(d)+'\n'); b.d=d
        print('%3d a %.6f rq %.6f Phi %.5f @%.3f Q0 %.5f K %.5g @%.3f xi2 %.1e/%.1e tl %+.2e g %dx%d %s'%(b.k,b.a,d['rq'],d['Phimax'],d['Phipos'],d['Q0ax'],d['Kmax'],d['Kpos'],d['xi2'],d['xi2b'],d['tl'],g.ny,g.nt,extra),flush=True); return d
    def reref(b):
        b.g.setref(lowpass(b.g,b.U,.7)); r=psolve(b.g,b.U,b.lam(),itmax=8)
        if r is None: print('  reref failed'); return False
        b.U=r[0]; b.setlam(r[1]) if PIN[0] else None; b.tangent(); return True
    def width(b): A=np.abs(b.g.ax(b.U)[1:-1,6]); y=b.g.y[1:-1]; m=y[A>.5*A.max()]; return y[A.argmax()],np.ptp(m)/2
    def regrid(b,ny,nt,al,par):
        g=b.g; h=mk(ny,nt,al,par,g.De,g.q); h.prof=g.prof; h.mode=g.mode; h.a0=g.a0; 
        if g.Ur is not None: h.setref(lowpass(h,regrid(g,g.Ur,h),.7))
        r=psolve(h,regrid(g,b.U,h),b.lam(),itmax=9)
        if r is None: return False
        t=(regrid(g,b.tan[0],h),b.tan[1]) if b.tan else None; b.cur=regrid(g,b.cur,h) if b.cur is not None else None; b.g=h; b.U=r[0]; b.tan=t
        if t: b.tangent()
        return True
def kpar(b):
    """grid parameters from the curvature peak: centre, half width, density contrast"""
    g=b.g; _,d=g.F(b.U,b.a); K=kret(d).reshape(g.ny-2,g.nt-1).max(1); y=g.y[1:-1]; from scipy.interpolate import PchipInterpolator as P
    t=np.linspace(y[0],y[-1],8001); k=np.exp(P(y,np.log(K))(t)); j=k.argmax(); lo=j
    while lo>0 and k[lo]>.5*k[j]: lo-=1
    hi=j
    while hi<8000 and k[hi]>.5*k[j]: hi+=1
    hw=(t[hi]-t[lo])/2; w=float(np.clip(1.5*hw,.008,.25)); return float((t[hi]+t[lo])/2),w,float(np.clip(.2/w,1.,14.))
ALM=float(os.environ.get('ALM','5.3'))
CA=float(os.environ.get('CA','2.2'))
def alfor(b):
    g=b.g; _,d=g.F(b.U,b.a); K=kret(d).reshape(g.ny-2,g.nt-1); k=K[K.max(1).argmax()][::-1]; th=g.th[1:][::-1]; j=np.argmax(k<.5*k[0]); u=th[j-1]+(th[j]-th[j-1])*(np.log(k[j-1]/(.5*k[0]))/np.log(k[j-1]/k[j])); x=CA*u
    from scipy.optimize import brentq
    return float(np.clip(brentq(lambda a:np.pi/2*a/np.sinh(a)-x,.01,20) if x<1.5 else 0,3.2,ALM))
def fitgrid(b,ny,nt,force=False):
    y0,w,A=kpar(b); p=b.g.par
    if not force and abs(y0-p[0])<.35*w and .7<p[1]/w<1.35 and b.g.ny==ny and b.g.nt==nt: return None
    return b.regrid(ny,nt,alfor(b),(y0,w,A))
FAC=float(os.environ.get('FAC','.45'))
SHM=float(os.environ.get('SHM','.72'))
DLK=float(os.environ.get('DLK','.3'))
import importlib
class _R:
    def __getattr__(s,k): return getattr(importlib.import_module('remap'),k)
remap=_R()
XB=float(os.environ.get('XB','5e-5'))
def tune(b):
    """when the DeTurck norm is too big, try other angular maps and keep the best"""
    import copy; best=None; a0=b.g.al; S=(b.g,b.U,b.tan,b.cur)
    for da in (0,.8,-.8,1.6):
        if da:
            b.g,b.U,b.tan,b.cur=S; sv=b.tan
            try: ok=b.regrid(b.g.ny,b.g.nt,float(np.clip(a0+da,3.2,8.)),b.g.par)
            except Exception: ok=False
            if not ok: continue
        x=b.g.diag(b.U,b.a); _,dd=b.g.F(b.U,b.a); x=np.abs(dd['xi2']).reshape(b.g.ny-2,b.g.nt-1)[:,b.g.th[1:]>.012].max()
        if best is None or x<best[0]: best=(x,b.g,b.U,b.tan,b.cur,b.g.al)
        if x<XB: break
    b.g,b.U,b.tan,b.cur=best[1:5]; print('  tune al %.2f -> %.2f xi2b %.1e'%(a0,best[5],best[0]),flush=True); return b.rec('tuned')
def run(b,h=.3,hmax=12.,nmax=60,tmax=3000,stop=lambda b:False,ny=104,nt=32,rr=2,hmin=1e-3,xmax=float(os.environ.get('XM','1e-3'))):
    t0=time.time(); k0=b.k
    while b.k-k0<nmax and time.time()-t0<tmax:
        K0=b.d['Kmax']
        if b.step(h):
            d=b.rec('h %.3g'%h); sl=abs(np.log(b.d['Kmax']/K0))/h; b.save('last'); b.save('k%03d'%b.k); h=min(h*(1.4 if b.g.its<=4 else 1. if b.g.its<=5 else .7),hmax,DLK/max(sl,1e-6))
            if stop(b): return 'stop'
            ok=None
            if remap.shear(b)>SHM: ok=remap.orth(b,ny=ny,nt=nt,fac=FAC)
            if ok is None: ok=fitgrid(b,ny,nt)
            if ok is not None: print('  regrid',ok,np.round(b.g.par,3),'al %.2f'%b.g.al,flush=True); 
            if ok: d=b.rec('regridded')
            if d['xi2b']>XB: d=tune(b); ok=True
            if d['xi2b']>xmax: return 'xi2 too large'
            if ok: pass
            elif b.k%rr==0: b.reref()
        else:
            h/=1.8
            if h<hmin: b.rec('STUCK'); return 'stuck'
    return 'done'
