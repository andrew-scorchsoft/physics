# climb2.py start.pkl name nit rad : climb in the SHAPE of the edge field, with the amplitude kept at its own top after every step (reduced function = top in amplitude). Same linear algebra as search.py
import light; from light import *; from search import *
H0=float(os.environ.get('H0','-50'))
from search import refold as _rf
def refold(b): return _rf(b,float(os.environ.get('RT','5e-4')),10)
def amp(b,itmax=5,tol=3e-6):
    """Newton in ln(amplitude) until the predicted gain is below tol; returns shift, G, X"""
    global H0
    f=0.; L=[]
    for it in range(itmax):
        G,X=grad(b,light.NN); c=np.array([t[0] for t in light.NN]); g=float(G@c); L.append((f,g))
        if len(L)>1 and abs(L[-1][0]-L[-2][0])>2e-4:
            h=(L[-1][1]-L[-2][1])/(L[-1][0]-L[-2][0]); H0=float(np.clip(h,2*H0,.5*H0)) if h<0 else H0
        if .5*g*g/abs(H0)<tol: return f,G,X
        x=float(np.clip(-g/H0,-.02,.02)); S=(b.g,b.U,b.g.q,b.g.Ur,light.NN,b.tan)
        while not (move(b,c*(np.exp(x)-1),X,G) and refold(b)):
            b.g,b.U,b.g.q,_,sp,b.tan=S; setspec(b,sp); x/=3
            if abs(x)<1e-4: return None
        f+=x
    return f,G,X
def mixed(b,G,X,dx=.004):
    """d(gradient)/d ln(amplitude) by one amplitude step: gives the mixed second derivatives and the curvature in amplitude"""
    global H0
    S=(b.g,b.U,b.g.q,b.g.Ur,light.NN,b.tan); c=np.array([t[0] for t in light.NN]); D=c*(np.exp(dx)-1); r=None
    if move(b,D,X,G) and refold(b): G1,_=grad(b,light.NN); r=(G1-G)/dx
    b.g,b.U,b.g.q,_,sp,b.tan=S; setspec(b,sp)
    if r is None or float(r@c)>=0: print('  mixed failed',flush=True); return None
    H0=float(r@c); return -r/H0
def tr(H,g,r):
    w,V=np.linalg.eigh(-H); gg=V.T@g; f=lambda m:np.linalg.norm(gg/(w+m)); lo=max(0,-w.min())+1e-12
    if w.min()>0 and f(0)<=r: return V@(gg/w)
    hi=lo+np.linalg.norm(g)/r+1
    for _ in range(200):
        m=(lo+hi)/2
        if f(m)>r: lo=m
        else: hi=m
    return V@(gg/(w+m))
if __name__=='__main__':
    f,name,nit,rad=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]); nb=float(os.environ.get('NB','4')); ks=json.loads(os.environ['WID']); t0=time.time()
    b=start(f,name,[[0.,w,nb] for w in ks]); assert refold(b); r=amp(b); assert r; _,G,X=r
    M,P,R=gram(light.NN); w,V=np.linalg.eigh(M); keep=w>float(os.environ.get('REG','1e-5'))*w.max(); C=lambda:np.array([t[0] for t in light.NN])
    W=V[:,keep]/np.sqrt(w[keep])*np.sqrt(C()@M@C()); g=W.T@G; n=len(g); H=-float(os.environ.get('HS','.05'))*np.eye(n); v=np.zeros(n); Q=b.g.q/b.g.De; print('dims',n); out(b,'f00','|g| %.4f H0 %.1f'%(np.linalg.norm(g),H0))
    E=lambda:(lambda e:e/np.linalg.norm(e))(np.linalg.lstsq(W,C(),rcond=None)[0])
    mx=mixed(b,G,X); v=W.T@mx if mx is not None else v; print('  mixed: H0 %.1f |v| %.3f'%(H0,np.linalg.norm(v)),flush=True)
    for i in range(1,nit+1):
        e=E(); Pj=np.eye(n)-np.outer(e,e); ga=float(G@C()); Qc=Q+.5*ga*ga/abs(H0); g=Pj@(W.T@G)+ga*(Pj@v); d=Pj@tr(Pj@H@Pj-1.*np.outer(e,e),g,rad); pre=g@d+.5*d@H@d; S=(b.g,b.U,b.g.q,b.g.Ur,light.NN,b.tan); c0=C(); x=float(np.clip(v@d,-.05,.05))
        D=(c0+W@d)*np.exp(x)-c0; ok=move(b,D,X,G) and refold(b); r=amp(b) if ok else None
        if r:
            s,G1,X1=r; q1=b.g.q/b.g.De; gb=float(G1@C()); qc=q1+.5*gb*gb/abs(H0); g1=Pj@(W.T@G1)+gb*(Pj@v); y=g1-g-H@d
            if abs(y@d)>1e-8*np.linalg.norm(y)*np.linalg.norm(d): H=H+np.outer(y,y)/(y@d)
            rho=(qc-Qc)/pre; print('  try |d| %.4f predicted %+.6f got %+.6f  amp shift %+.4f (guess %+.4f) H0 %.0f'%(np.linalg.norm(d),pre,qc-Qc,s+x,x,H0),flush=True)
        if r and qc>Qc:
            Q,G,X,g=q1,G1,X1,W.T@G1; nd=np.linalg.norm(d); rad=rad*(1.8 if rho>.6 and nd>.8*rad else 1. if rho>.25 else .6); out(b,'f%02d'%i,'|g| %.4f t %.0f top %.6f'%(np.linalg.norm(g1),time.time()-t0,qc)); b.save('best')
            grid(b); refold(b); G,X=grad(b,light.NN); g=W.T@G; Q=b.g.q/b.g.De; mx=mixed(b,G,X); v=W.T@mx if mx is not None else v; print('  mixed: H0 %.1f |v| %.3f'%(H0,np.linalg.norm(v)),flush=True)
        else:
            b.g,b.U,b.g.q,_,sp,b.tan=S; setspec(b,sp); rad=min(rad,np.linalg.norm(d))/3; print('  rejected, radius',rad,bool(r),flush=True)
            if rad<2e-3: break
    print('END',flush=True)
