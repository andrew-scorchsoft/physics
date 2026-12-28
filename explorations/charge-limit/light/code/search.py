# search.py start.pkl name nit step [mode]
# Follow the FOLD charge directly while the edge field changes. At a fold, dq_fold/dc_k needs one linear solve with extra right-hand sides:
#   dlam_fold/dc_k = -(t.X_k)/(t.X_lam), X_k = response to the edge-field change phi_k, X_lam = response to q.  Then climb in the space of edge fields.
import light; from light import *; from remap import orth,shear
NY=int(os.environ.get('NY',96)); NT=int(os.environ.get('NT',38))
def linm(b,mus):
    g=b.g; R,d,c=g.F(b.U,b.a,True); q=g.q; e=1e-5; g.q=q+e; Fp=g.F(b.U,b.a)[0]; g.q=q-e; Fm=g.F(b.U,b.a)[0]; g.q=q; Fa=(Fp-Fm)/(2*e)*g.De/SQ; B=[-R.ravel(),-Fa.ravel()]
    for m in mus: T=np.zeros(g.shape); T[1:,0,5]=m[1:]; T[-1,:,5]=0 if g.ir else m[-1]; T[-1,0,5]=m[-1]; B.append(T.ravel())
    X=g.btsolve(c,np.stack(B,1)); return [X[:,k].reshape(g.shape) for k in range(X.shape[1])]
def mub(g,t):
    f=light.profof([[1.]+list(t[1:])]); 
    with np.errstate(all='ignore'): m=np.where(np.isinf(g.R),0,g.R*f(np.where(np.isinf(g.R),1,g.R)))
    if t[2]==1: m[-1]=t[1]
    return m
def setspec(b,sp):
    light.NN=sp; b.g.setmu(sp)
def grid(b,force=False):
    ok=orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT,force)
    if ok: b.cur=None; b.tangent(); up(b)
    else: b.reref(); up(b)
def up(b):   # tangent points to larger peak scalar
    top=float((b.tan[0][...,6]@b.g.wax)[(b.U[...,6]@b.g.wax).argmax()])
    if top<0: b.tan=(-b.tan[0],-b.tan[1])
def refold(b,tol=2.5e-3,itmax=8):
    """move along the branch to dq/ds=0. K must stay on the fold nearest to the start"""
    b.cur=None; b.tangent(); up(b); h0=None; hist=[(0.,b.tan[1])]; s=0.; kap=getattr(b,'kap',.1)
    for it in range(itmax):
        t=b.tan[1]
        if abs(t)<tol: b.kap=kap; return True
        h=float(np.clip(-t/kap,-1.2,1.2)); b.cur=None; ok=b.step(h)
        if not ok:
            h/=3; ok=b.step(h)
            if not ok: return False
        up(b); s+=h; hist.append((s,b.tan[1])); k=(hist[-1][1]-hist[-2][1])/h; kap=float(np.clip(k,.02,1.)) if k>0 else kap
    b.kap=kap; return abs(b.tan[1])<4*tol
def grad(b,terms):
    X=linm(b,[mub(b.g,t) for t in terms]); T=b.tan[0]; den=ip(T,X[1]); G=np.array([-ip(T,x)/den for x in X[2:]])/SQ; return G,X
def move(b,dc,X,G):
    """apply the change dc of coefficients: predictor from the linear responses, corrector at fixed arclength"""
    dl=float(G@dc)*SQ; dU=sum(d*x for d,x in zip(dc,X[2:]))+dl*X[1]; U0,l0,sp0=b.U,b.lam(),light.NN; T=b.tan[0]; nn=b.nn()
    setspec(b,[[t[0]+float(d)]+list(t[1:]) for t,d in zip(sp0,dc)]); V=pred(b.U,dU,None,1.); V[:,0]=b.g.dbc(b.a)[:,0]; 
    if not b.g.ir: V[-1]=b.g.dbc(b.a)[-1]
    val=ip(T,V)/nn
    r=b.g.solve(V,l0+dl,con=(T*WF/nn,0.,val),itmax=9)
    if r is None or r[0][...,LG].min()<=0: setspec(b,sp0); b.g.q=l0*b.g.De/SQ; return False
    b.U=r[0]; b.setlam(r[1]); return True
def gram(terms):
    x=np.linspace(np.log(.02),np.log(200),1500); R=np.exp(x); P=np.array([R*light.profof([[1.]+list(t[1:])])(R) for t in terms]); D=np.gradient(P,x,axis=1); return (P@P.T+.3*D@D.T)*(x[1]-x[0]),P,R
def out(b,tag,extra=''):
    d=b.rec(tag); b.save(tag); sp=light.NN; print('FOLD %s q %.6f tl %+.1e K %.4g Phi %.4f xi2b %.1e nodes %.1e %s\n   spec %s'%(tag,b.g.q/b.g.De,b.tan[1],d['Kmax'],d['Phimax'],d['xi2b'],d['nodes'],extra,json.dumps([[round(t[0],5)]+list(t[1:]) for t in sp])),flush=True)
def start(f,name,terms=None):
    b=Br.load(f,name,'q'); b.name=name; n=light.NN
    if not isinstance(n,list): n=[[1.,1.,n]]
    sp=[[t[0]*b.a]+list(t[1:]) for t in n]
    for t in terms or []:
        if not any(abs(u[1]-t[1])<1e-9 and u[2:]==t[2:] for u in sp): sp.append(t)
    light.NN=sp; b.a=1.; b.g.a0=1.; light.PIN[0]=True; setspec(b,sp); b.tan=None; 
    if getattr(b,'oldmap',False) or b.g.ny!=NY or b.g.nt!=NT: ok=b.regrid(NY,NT,alfor(b),kpar(b)); assert ok
    b.tangent(); up(b); grid(b); return b
if __name__=='__main__':
    f,name,nit,rad=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]); nb=float(os.environ.get('NB','4')); ks=json.loads(os.environ.get('WID','[0.35,0.5,0.71,1,1.41,2,2.83,4,5.66,8,16]')); fixed=os.environ.get('NOTAIL')
    b=start(f,name,[[0.,w,nb] for w in ks]); assert refold(b),'no fold'; t0=time.time()
    M,P,R=gram(light.NN); w,V=np.linalg.eigh(M); keep=w>float(os.environ.get('REG','1e-4'))*w.max(); W=V[:,keep]/np.sqrt(w[keep]); size=np.sqrt(np.array([t[0] for t in light.NN])@M@np.array([t[0] for t in light.NN])); W=W*size   # coefficients c=W xi, |dxi|=relative change of the edge field
    G,X=grad(b,light.NN); g=W.T@G; n=len(g); H=-.3*np.eye(n); print('dims',n,'size',size); out(b,'f00','|g| %.4f'%np.linalg.norm(g)); Q=b.g.q/b.g.De
    def tr(H,g,r):   # trust-region step for a maximum
        w,V=np.linalg.eigh(-H); gg=V.T@g; f=lambda m:np.linalg.norm(gg/(w+m)); m=max(0,-w.min()+1e-9)
        if w.min()>0 and f(0)<=r: m=0
        else:
            lo,hi=max(0,-w.min())+1e-12,max(0,-w.min())+np.linalg.norm(g)/r+1
            for _ in range(200):
                m=(lo+hi)/2
                if f(m)>r: lo=m
                else: hi=m
        return V@(gg/(w+m))
    for i in range(1,nit+1):
        d=tr(H,g,rad); D=W@d; pre=g@d+.5*d@H@d; S=(b.g,b.U,b.g.q,b.g.Ur,light.NN,b.tan); ok=move(b,D,X,G) and refold(b)
        if ok:
            q1=b.g.q/b.g.De; G1,X1=grad(b,light.NN); g1=W.T@G1; yv=g1-g; r=yv-H@d
            if abs(r@d)>1e-8*np.linalg.norm(r)*np.linalg.norm(d): H=H+np.outer(r,r)/(r@d)   # SR1
            rho=(q1-Q)/pre; print('  try |d| %.3f predicted %+.6f got %+.6f'%(np.linalg.norm(d),pre,q1-Q),flush=True)
        if ok and q1>Q:
            Q,G,X,g=q1,G1,X1,g1; rad=rad*(1.8 if rho>.6 and np.linalg.norm(d)>.8*rad else 1. if rho>.25 else .6); out(b,'f%02d'%i,'|g| %.4f t %.0f'%(np.linalg.norm(g),time.time()-t0)); b.save('best')
            g0=b.g; grid(b)
            if b.g is not g0 or True: refold(b); G,X=grad(b,light.NN); g=W.T@G; Q=b.g.q/b.g.De
        else:
            b.g,b.U,b.g.q,_,sp,b.tan=S; setspec(b,sp); rad/=3; print('  rejected, radius',rad,ok,flush=True)
            if rad<1e-3: break
