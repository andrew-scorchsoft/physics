# Non-extremal hovering hole, 2D Einstein-DeTurck, one conformal chart.
# spherical (hyperbolic-space) coordinates R, c=cos(beta) about the hole; hole at R=rh (y=0, even coordinate), boundary R=inf (y=1).
# Poincare horizon = the single boundary point c=+1. Static time = Poincare time. Units: chart centre at Poincare height 1; mu'(r')=z0 a(1+z0^2 r'^2)^(-n/2), r'=cot(beta/2)
# reference: gtt=-f N1^2/(1+R^2), f=(1-rh/R)(1+R^2+rh R+rh^2-b rh/R), N1=sqrt(1+R^2)-chi R c, chi=1-(rh/R)^6 : kappa_ref=(1+3rh^2-b)/(2rh), constant on the horizon
# unknown Q: gtt=P0 Q0, gyy=P1 Q1, gCC=P2 Q2, gyC=P3 Q3, gphph=P4 Q4, A_t=P5 Q5 (P5=y^2: zero potential on the hole), Phi=P6 Q6
from fd2 import *; import sympy as sp, pickle, sys, functools, time
from hov import eqsG
@functools.lru_cache(None)
def prefs():
    y,C,rh,ep,sg,De,b=sp.symbols('y C rh ep sg De b',positive=True)
    d=sg*y**2/(1-y**2); R=rh+d; f=d/R*(1+R**2+rh*R+rh**2-b*rh/R); den=(1+C)+ep**2*(1-C); c=((1+C)-ep**2*(1-C))/den; s2=4*ep**2*(1-C)*(1+C)/den**2
    X=rh/R; N1=(1+R**2*s2)/(sp.sqrt(1+R**2)+R*c)+X**6*R*c
    Rp=2*sg*y/(1-y**2)**2; cp=sp.diff(c,C); goy=2*sg/(1-y**2)**2/sp.sqrt(sg/(1-y**2)/R*(1+R**2+rh*R+rh**2-b*rh/R))  # Rp/sqrt f
    P=[-f*N1**2/(1+R**2),goy**2,R**2*cp**2/s2,y*goy*R*cp,R**2*s2,y**2,(1+R**2)**(-(De-1)/2)]; out=[]
    for p in P: out.append([p,sp.diff(p,y),sp.diff(p,C),sp.diff(p,y,2),sp.diff(p,y,C),sp.diff(p,C,2)])
    return sp.lambdify((y,C,rh,ep,sg,De,b),out,'numpy',cse=True)
def ymap(ny,dl):  # half-offset uniform u, y odd in u, y(1)=1
    u=(np.arange(ny)+.5)/(ny-.5)
    if isinstance(dl,tuple):  # odd analytic map with node density 1/sqrt(y^2+d^2)+A+2B/(1-y^2+w): clusters at the hole and at the boundary
        d,A,B,w=dl; k=np.sqrt(1+w); f=lambda y:np.arcsinh(y/d)+A*y+2*B/k*np.arctanh(y/k); fp=lambda y:1/np.sqrt(y*y+d*d)+A+2*B/(1-y*y+w); lo,hi=np.zeros(ny),np.ones(ny); t=f(1.)*u
        for _ in range(60): m=(lo+hi)/2; g=f(m)<t; lo=np.where(g,m,lo); hi=np.where(g,hi,m)
        y=(lo+hi)/2; y-=(f(y)-t)/fp(y); y[-1]=1.; return y
    s=np.arcsinh(1/dl); return dl*np.sinh(s*u)
class HN(G2):
    def __init__(s,nt,ny,De,q,rh,b,z0,a,ep=.6,sg=1.,dl=.3,n=8.):
        s.nt,s.ny,s.De,s.q=nt,ny,De,q; s.p=dict(rh=rh,b=b,z0=z0,a=a,T=(1+3*rh**2-b)/(4*np.pi*rh*z0)); s.ep,s.sg,s.dl,s.n_=ep,sg,dl,n
        s.y=y=ymap(ny,dl); s.n=ny*nt*nf; s.shape=(ny,nt,nf); s.C=np.cos(np.pi*(np.arange(nt)+.5)/nt); s.DC=lag2(s.C); s.DCC=s.DC@s.DC; h=s.hw; s.st=[]
        ye=np.r_[-y[:h][::-1],y]   # mirrored nodes, all Q even in y
        for i in range(ny):
            lo,hi=i-h,min(ny-1,i+h)
            lo=max(lo,-h); c=fornberg(y[i],ye[lo+h:hi+h+1],2); L=max(lo,0); w=np.zeros((hi-L+1,3))
            for k,j in enumerate(range(lo,hi+1)): w[(j if j>=0 else -1-j)-L]+=c[k]
            s.st.append((L,hi,w[:,1],w[:,2]))
        s.w0=np.zeros((h+0,)); L=1/np.array([np.prod([(0-ye[j])/(ye[i]-ye[j]) if j!=i else 1 for j in range(2*h)]) for i in range(2*h)])**-1; s.w0=L[h:]+L[:h][::-1]
        t=ep**2*(1-s.C)/(1+s.C); s.c=(1-t)/(1+t); s.rb=np.sqrt(1/t); s.ref=None; s.Ur=None; s.setP(); s.hom=None
    def setP(s):
        p=s.p; p['b']=1+3*p['rh']**2-4*np.pi*p['rh']*p['z0']*p['T']
        s.R=s.p['rh']+s.sg*s.y[:-1]**2/(1-s.y[:-1]**2)
        Y,CC=np.meshgrid(s.y[:-1],s.C,indexing='ij'); s.P=[[np.broadcast_to(np.asarray(k,float),Y.size).copy() for k in f] for f in prefs()(Y.ravel(),CC.ravel(),s.p['rh'],s.ep,s.sg,s.De,s.p['b'])]; s.ref=None
    def set(s,**k): s.p.update(k); s.setP()
    def setref(s,Ur): s.Ur=None if Ur is None else Ur.copy(); s.ref=None
    def ads(s): U=np.zeros(s.shape); U[...,[0,1,2,4]]=1; return U
    def bdy(s): T=s.ads()[-1]; T[:,5]=s.p['a']*s.p['z0']*(1+s.p['z0']**2*s.rb**2)**(-s.n_/2); return T
    def T_(s): return (1+3*s.p['rh']**2-s.p['b'])/(4*np.pi*s.p['rh'])   # Hawking temperature in units of the chart; times z0^-1 for profile units
    def jets2(s,U):
        U1,U2=s.ds(U); Z=lambda M,F:np.einsum('ij,kjf->kif',M,F); return np.array([U,U1,Z(s.DC,U),U2,Z(s.DC,U1),Z(s.DCC,U)])
    def F(s,U,jac=False):
        if s.ref is None and s.Ur is not None:
            w=np.moveaxis(s.jets2(s.Ur)[:,:-1],3,1).reshape(6,nf,-1).copy(); w[:,5:]=0; _,d=eqsG(s.P,w,s.q,s.De,None); s.ref=(d['G'],d['dG'])
        J=s.jets2(U); v=np.moveaxis(J[:,:-1],3,1).reshape(6,nf,-1); F0,d=eqsG(s.P,v,s.q,s.De,s.ref); s.ref=d['ref']
        R=np.zeros(s.shape); R[:-1]=np.moveaxis(F0.reshape(nf,s.ny-1,s.nt),0,2); R[-1]=U[-1]-s.bdy()
        if s.hom is not None: R=R-s.hom[0]*s.hom[1]
        if not jac: return R,d
        M=v.shape[2]; c=np.zeros((6,nf,nf,M)); h=1e-30; gi=d['gi']; pn=[-.5]*5+[1.,1.]
        for e in range(nf): c[3,e,e]=pn[e]*gi[1,1]; c[5,e,e]=pn[e]*gi[2,2]; c[4,e,e]=2*pn[e]*gi[1,2]
        CH=300
        for b in range(0,M,CH):
            sl=slice(b,b+CH); vc=v[:,:,sl].astype(complex); Ps=[[k[sl] for k in f] for f in s.P]; rf=(s.ref[0][...,sl],s.ref[1][...,sl])
            for k in range(3):
                for f in range(nf): vc[k,f]+=1j*h; c[k,:,f,sl]=eqsG(Ps,vc,s.q,s.De,rf)[0].imag/h; vc[k,f]-=1j*h
        return R,d,c.reshape(6,nf,nf,s.ny-1,s.nt)
    def rowblocks(s,c,i):
        nb=s.nt*nf; nt=s.nt; I1=np.eye(nt)
        if i==s.ny-1: return [(i,np.eye(nb))]
        lo,hi,c1,c2=s.st[i]; C=c[:,:,:,i]
        A1=C[1][:,:,:,None]*I1+C[4][:,:,:,None]*s.DC; A2=C[3][:,:,:,None]*I1; A0=C[0][:,:,:,None]*I1+C[2][:,:,:,None]*s.DC+C[5][:,:,:,None]*s.DCC; out=[]
        for b in range(lo,hi+1):
            B=c1[b-lo]*A1+c2[b-lo]*A2
            if b==i: B=B+A0
            out.append((b,np.transpose(B,(2,0,3,1)).reshape(nb,nb)))
        return out
    def dF(s,U,k):  # derivative of the residual wrt a parameter
        v0=s.p[k]; e=1e-5*max(1,abs(v0)) if k!='T' else 1e-6; s.set(**{k:v0+e}); Rp=s.F(U)[0]; s.set(**{k:v0-e}); Rm=s.F(U)[0]; s.set(**{k:v0}); return (Rp-Rm)/2/e
    def newton(s,U,free=None,con=None,itmax=14,tol=1e-8,verb=0,cap=.6):
        """free: name of a parameter to be solved for; con=(w,al,val): <w,U>+al*p=val"""
        U=U.copy(); sts=[]
        for it in range(itmax):
            rhs=[]
            if free: rhs=[-s.dF(U,free).ravel()]
            R,d,c=s.F(U,True); X=s.btsolve(c,np.stack([-R.ravel()]+rhs,1)); X=[X[:,k].reshape(s.shape) for k in range(X.shape[1])]; dU=X[0]; dp=0.
            if free: w,al,val=con; dp=(val-(w*U).sum()-al*s.p[free]-(w*X[0]).sum())/((w*X[1]).sum()+al); dU=X[0]+dp*X[1]
            st=max(np.abs(dU).max(),abs(dp)); f=min(1,cap/st); U+=f*dU; sts.append(st)
            if free: s.set(**{free:s.p[free]+f*dp})
            if verb: print('   it',it,'step %.2e res %.2e'%(st,np.abs(R).max()),free and s.p[free],flush=True)
            if not np.isfinite(st) or st>1e4: return None
            if st<tol or (it>2 and st<1e-6 and st>.2*sts[-2]): s.Tan=X[1] if free else None; return U
        return None
    def info(s,U):
        _,d=s.F(U); K=kret(d).reshape(s.ny-1,s.nt); H=np.tensordot(s.w0,U[:s.hw],1); rh=s.p['rh']
        wq=np.pi/s.nt*np.sin(np.pi*(np.arange(s.nt)+.5)/s.nt)  # Fejer-like weights
        wq=fejer(s.nt); cp=4*s.ep**2/((1+s.C)+s.ep**2*(1-s.C))**2; rp2=rh**2*(wq*cp*np.sqrt(np.abs(H[:,2]*H[:,4]))).sum()/2
        # charge: Q=(1/4pi) int F_{ty}/sqrt(-gtt gyy) dA, A=y^2 Q5
        P0y2=-s.P0h()  # -gtt/y^2 at y=0 prefactor
        E=2*H[:,5]/np.sqrt(P0y2*H[:,0]*s.P[1][0].reshape(s.ny-1,s.nt)[0]*0+P0y2*H[:,0]*s.P1h()*H[:,1]); Qh=rh**2*(wq*cp*E*np.sqrt(np.abs(H[:,2]*H[:,4]))).sum()/2
        with np.errstate(all='ignore'): i=np.unravel_index(np.argmax(np.abs(U[...,6][:-1]*s.P[6][0].reshape(s.ny-1,s.nt))),(s.ny-1,s.nt))
        Ph=U[...,6][:-1]*s.P[6][0].reshape(s.ny-1,s.nt); T=s.T_()/s.p['z0']
        return dict(a=s.p['a'],T=T,rp=np.sqrt(rp2),Q=Qh,xi2=np.abs(d['xi2']).max(),K=K.max(),reg=np.abs(H[:,0]-H[:,1]).max(),PhiH=np.abs(H[:,6]).max()*(1+rh**2)**(-(s.De-1)/2),PhiM=np.abs(Ph).max(),RM=s.R[i[0]],Qmin=U[...,[0,1,2,4]].min(),H1=(H[:,1].min(),H[:,1].max()),H2=(H[:,2].min(),H[:,2].max()))
    def P1h(s): rh=s.p['rh']; return 4*s.sg*rh/(1+3*rh**2-s.p['b'])
    def P0h(s): rh=s.p['rh']; return -s.sg/rh*(1+3*rh**2-s.p['b'])
    def save(s,U,fn): pickle.dump(dict(U=U,p=dict(s.p),nt=s.nt,ny=s.ny,De=s.De,q=s.q,ep=s.ep,sg=s.sg,dl=s.dl,n=s.n_,Ur=s.Ur),open(fn,'wb'))
def load(fn,**k):
    d=pickle.load(open(fn,'rb')); g=HN(d['nt'],d['ny'],d['De'],d['q'],d['p']['rh'],d['p']['b'],d['p']['z0'],d['p']['a'],d['ep'],d['sg'],d['dl'],d['n']); g.Ur=d.get('Ur'); return g,d['U']
def lag2(x):
    n=len(x); w=np.array([1/np.prod(2*(x[i]-np.delete(x,i))) for i in range(n)]); D=np.array([[w[j]/w[i]/(x[i]-x[j]) if i!=j else 0 for j in range(n)] for i in range(n)]); D-=np.diag(D.sum(1)); return D
def fejer(n):
    th=np.pi*(np.arange(n)+.5)/n; return np.array([2/n*(1-2*sum(np.cos(2*j*t)/(4*j*j-1) for j in range(1,n//2+1))) for t in th])
def fmt(d): return ' '.join('%s=%s'%(k,('(%.4f,%.4f)'%v if isinstance(v,tuple) else '%.6g'%v)) for k,v in d.items())
if __name__=='__main__':
    # 1. Jacobian check. 2. exact RN-AdS (global time) must have zero residual when used as its own reference
    rng=np.random.default_rng(0); g=HN(9,16,6,6.,.4,.5,1.8,1.); U=g.ads()+.05*rng.random(g.shape); U[...,5]+=.7; U[...,6]+=.2
    R,d,c=g.F(U,True); X=rng.random(g.shape); e=1e-6; JX=(g.F(U+e*X)[0]-g.F(U-e*X)[0])/2/e; nb=g.nt*nf; Y=np.zeros(g.n)
    for i in range(g.ny):
        for j,B in g.rowblocks(c,i): Y[i*nb:i*nb+nb]+=B@X.ravel()[j*nb:j*nb+nb]
    print('jac rel',(np.abs(Y-JX.ravel()).reshape(g.shape).max((1,2))/np.abs(Y).reshape(g.shape).max((1,2))).max(),'fejer',fejer(12).sum())
    print('btsolve',np.abs(g.btsolve(c,Y.reshape(-1,1))[:,0]-X.ravel()).max())
    for nt,ny in ((16,40),(24,60),(24,90)):
        rh=.4;Qf=.35; b=Qf**2/rh**2; g=HN(nt,ny,6,6.,rh,b,1.,0.,ep=1.); R=g.R[:,None]; c=g.c[None]; s2=1-c*c; N1=(1+R*R*s2)/(np.sqrt(1+R*R)+R*c)+(rh/R)**6*R*c
        U=g.ads(); U[:-1,:,0]=(1+R*R)/N1**2; U[-1,:,0]=1/(1-g.c)**2; U[:-1,:,5]=Qf/rh*(1-rh/R)/g.y[:-1,None]**2; U[-1,:,5]=Qf/rh
        J=g.jets2(U); vv=np.moveaxis(J[:,:-1],3,1).reshape(6,nf,-1); w=vv.copy(); w[:,5:]=0; _,d=eqsG(g.P,w,6.,6.,None); F,_=eqsG(g.P,vv,6.,6.,(d['G'],d['dG'])); FF=np.abs(F.reshape(7,ny-1,nt)); print(nt,ny,FF[:,:-10,4:].max((1,2)))
        g.ref=None; print(fmt(g.info(U)))
