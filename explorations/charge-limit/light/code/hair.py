from bare import *; from g3 import G3; import time,glob,re
def onset(De,q,n,tag='A'):
    fs=glob.glob('bare_%s_n%g_a*.pkl'%(tag,n)); L=sorted((float(re.search(r'_a([\d.]+)\.pkl',f)[1]),f) for f in fs); L.append((9e9,'bare_%s_n%g_last.pkl'%(tag,n)))
    prof=lambda R:(1+R*R)**(-n/2); prev=None
    for a,f in L:
        if a<1: continue
        d=pickle.load(open(f,'rb')); g=G2(d['nt'],d['y'],De,q,d.get('al') or 1.5,prof=prof); p=part(g,d['U'])[0]*np.sqrt(De*(De-3)) if De>3 else 0
        if p>1.05*q: continue
        qm=qmin(g,d['U'],De); 
        if qm<q:
            if prev is None: return d['a'],d,g
            return prev[0]+(d['a']-prev[0])*(prev[1]-q)/(prev[1]-qm),d,g
        prev=(d['a'],qm)
    return None
def mode(g,U):   # eigenmode by relinearising: solve kg block via inverse iteration on the full Jacobian
    q0=g.q; rng=np.ones(g.shape[:2]); R,d,c=g.F(U,0,True) if False else g.F(U,g._a,True)
    X=np.zeros(g.shape); X[1:-1,1:,6]=np.exp(-(np.log(g.R[1:-1,None])-np.log(1.))**2)*g.z[None,1:]
    for k in range(4):
        X[0]=X[-1]=0; X[:,0]=0; Y=g.btsolve(c,X.reshape(-1,1))[:,0].reshape(g.shape); X=Y/np.abs(Y[...,6]).max()
    X=X[...,6]; return X*np.sign(X.flat[np.abs(X).argmax()])
def lowpass(g,U,keep=.62):
    # drop the top Chebyshev modes in v (used only to clean an interpolated reference metric)
    N=2*g.nt-1; vf=np.cos(np.pi*np.arange(N+1)/N); B=np.cos(np.outer(np.arccos(vf),np.arange(N+1))); k=np.arange(N+1); fl=np.exp(-(k/(keep*N))**16.); M=B@np.diag(fl)@np.linalg.inv(B); n=g.nt; M=M[:n,:n]+M[:n,::-1][:,:n]
    V=np.einsum('ij,kjf->kif',M,U); V[:,0]=U[:,0]; return V
class Branch:
    def __init__(b,g,U,a,name,nn=None): b.g,b.U,b.a,b.name=g,U,a,name; b.log=open(name+'.log','a'); b.tan=None; b.k=0
    def sup(b): return b.g.ny*b.g.nt/8.
    def tangent(b):
        R,X=b.g.lin(b.U,b.a); tU=X[1]; ta=1.; nn=b.sup(); nr=np.sqrt((tU**2).sum()/nn+1); tU=tU/nr; ta=1/nr
        if b.tan is not None and (tU*b.tan[0]).sum()/nn+ta*b.tan[1]<0: tU,ta=-tU,-ta
        elif b.tan is None and (tU[...,6].sum()<0): tU,ta=-tU,-ta
        b.tan=(tU,ta); return b.tan
    def step(b,h,itmax=8):
        g=b.g; nn=b.sup(); tU,ta=b.tan
        val=((tU*b.U).sum()/nn+ta*b.a)+h
        try: r=g.newton(b.U+h*tU,b.a+h*ta,con=(tU/nn,ta,val),itmax=itmax)
        except Exception as e: return False
        if r is None: return False
        if r[0][...,[0,1,2,4]].min()<=0: return False
        V,a=r; dU,da=V-b.U,a-b.a; nr=np.sqrt((dU**2).sum()/nn+da**2)
        # true tangent from the last factorisation (dU/da=T)
        T=g.T; nt=np.sqrt((T**2).sum()/nn+1); sg=np.sign((T*dU).sum()/nn+da); b.tan=(sg*T/nt,sg/nt); b.U,b.a=V,a; b.k+=1; return True
    def rec(b,extra=''):
        g=b.g; d=g.diag(b.U,b.a); A=g.ax(b.U); i=1+np.argmax(A[1:-1,6]*1.); vev=(g.Dz[0]@b.U[...,6].T)
        # lapse on axis sqrt(-gtt)=sqrt(Q0)/R ; ratio to AdS sqrt(Q0); O(r)=vev/R^De
        with np.errstate(all='ignore'): O=vev/g.R**g.De
        d.update(O1=O[np.argmin(abs(g.R-.5))],proper=0); 
        s='%3d a %.6f Phi %.5f at %.4f  Q0ax %.5f at %.4f  Kmax %.5g at %.4f  xi2 %.1e ta %+.2e %s'%(b.k,b.a,d['Phimax'],d['Phipos'],d['Q0ax'],d['R0'],d['Kmax'],d['Kpos'],d['xi2'],b.tan[1] if b.tan else 0,extra)
        print(s,flush=True); b.log.write(s+'\n'); b.log.flush(); b.d=d; return d
    def save(b,t=''): pickle.dump(dict(U=b.U,a=b.a,y=b.g.y,nt=b.g.nt,al=b.g.al,De=b.g.De,q=b.g.q,tan=b.tan,Ur=getattr(b.g,'Ur',None)),open('%s_%s.pkl'%(b.name,t),'wb'))
    def regrid(b,y0,w,A,ny=None,nt=None,al=None):
        g=b.g; h=G3(nt or g.nt,ygrid(ny or g.ny,y0,w,A),g.De,g.q,al or g.al,g.prof); h.setref(lowpass(h,regrid(g,g.Ur,h)) if getattr(g,'Ur',None) is not None else None); h.prof=g.prof; h.par=(y0,w,A); U=regrid(g,b.U,h); r=h.newton(U,b.a)
        if r is None: return False
        old=b.tan; b.g=h; b.U=r[0]; b.par=(y0,w,A)
        if old: 
            t=regrid(g,old[0],h); b.tan=(t,old[1]); b.tangent()
        return True
def start(De,q,n,ny,nt,name,amp=.06,al=1.5,A=2.5,w=.12,tag='A'):
    prof=lambda R:(1+R*R)**(-n/2); on=onset(De,q,n,tag); a0,d,g0=on; print('onset a ~ %.5f'%a0,flush=True)
    U0=d['U']; r=g0.newton(U0,min(a0,d['a'])); y0=.5
    g=G3(nt,ygrid(ny,.62,w,A),De,q,al,prof); g.prof=prof; U=regrid(g0,r[0],g); r=g.newton(U,a0); U=r[0]; g._a=a0; X=mode(g,U)
    j=np.unravel_index(np.abs(X).argmax(),X.shape); V=U.copy(); V[...,6]=amp*X; W=np.zeros(g.shape); W[j[0],j[1],6]=1.
    r=g.newton(V,a0,con=(W,0.,amp),itmax=15); assert r is not None; b=Branch(g,r[0],r[1],name); b.a0=a0; b.tangent(); b.rec(); return b
def follow(b,h=.1,hmax=.4,nmax=60,tmax=3000,amax=20,adapt=True,stop=None):
    t0=time.time(); 
    while b.k<nmax and time.time()-t0<tmax and b.a<amax:
        if b.step(h): 
            d=b.rec('h %.3f'%h); b.save('last'); h=min(h*1.4,hmax)
            if b.k%5==0: b.save('k%d'%b.k)
            if stop and stop(b): break
            RR=int(os.environ.get('RR','4'))
            if RR and b.k%RR==0 and b.a>0:
                b.g.setref(b.U.copy()); r=b.g.newton(b.U,b.a,itmax=8)
                if r is None: print('reref failed'); 
                else: b.U=r[0]; b.tangent()
            if d['xi2']>float(os.environ.get('XT','1e-5')) and b.g.ny<190:
                p=b.g.par; Ax=b.g.ax(b.U)[1:-1]; y=b.g.y[1:-1]; P=np.abs(Ax[:,6]); hw=np.ptp(y[P>.5*P.max()])/2
                ok=b.regrid(y[P.argmax()],hw,p[2],b.g.ny+12,b.g.nt+(4 if b.g.nt<40 else 0),b.g.al); print('  refine',ok,b.g.ny,b.g.nt,b.g.al,flush=True); h=min(h,2.)
                if ok: b.g.par=(y[P.argmax()],hw,p[2]); b.rec('refined'); continue
            if adapt and b.k%4==0:
                Ax=b.g.ax(b.U)[1:-1]; y=b.g.y[1:-1]; P=np.abs(Ax[:,6]); y0=y[P.argmax()]; hw=np.ptp(y[P>.5*P.max()])/2
                if abs(y0-b.g.par[0])>.4*b.g.par[1] or b.g.par[1]>1.6*hw or b.g.par[1]<.4*hw:
                    if not b.regrid(y0,max(hw,.015),b.g.par[2]): print('regrid failed')
                    else: b.g.par=(y0,max(hw,.015),b.g.par[2]) if len(b.g.par)==3 else None; print('  regrid %.3f %.3f'%(y0,hw),flush=True)
        else:
            h/=2.5
            if h<1e-4: b.rec('STUCK'); b.save('stuck'); return 'stuck'
    b.save('end'); return 'done'
if __name__=='__main__':
    De,rq,n=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); ny,nt=int(sys.argv[4]),int(sys.argv[5]); amax=float(sys.argv[6]); nmax=int(sys.argv[7])
    name='g_D%g_r%g_n%g'%(De,rq,n); al=float(sys.argv[8]) if len(sys.argv)>8 else 2.8; b=start(De,rq*De,n,ny,nt,name,al=al); b.g.par=(.62,.12,2.5)
    print(follow(b,amax=amax,nmax=nmax,hmax=8.,tmax=6000))
