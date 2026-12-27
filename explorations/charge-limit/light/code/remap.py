from light import *
import fd2
from scipy.interpolate import RectBivariateSpline as RB, CubicSpline as CS, make_interp_spline as MI
def orth(b,par=None,ny=None,nt=None,al=None,fac=1.,verb=0,maponly=None):
    """change coordinates so that surfaces of constant s are orthogonal to surfaces of constant z (Q3=0), then re-solve with the result as reference"""
    g=b.g; ny=ny or g.ny; nt=nt or g.nt
    if par is None:   # find where the curvature peak lands in the new coordinate and centre the grid there
        y0,w,_=kpar(b); par=(y0,w,1.); al=alfor(b); t=np.linspace(.004,.996,400); Yt=orth(b,par,ny,nt,al,fac,maponly=t); m=np.abs(Yt-y0)<w/1.5; yl,yr=np.interp(y0-w/1.5,Yt,t),np.interp(y0+w/1.5,Yt,t); w1=float(np.clip(1.5*(yr-yl)/2,.008,.25)); par=(float((yl+yr)/2),w1,float(np.clip(.2/w1,1.,14.)))
    h=mk(ny,nt,al or g.al,par,g.De,g.q); h.prof=g.prof; h.mode=g.mode; h.a0=g.a0
    # source on (y,v), symmetric in v; splines of degree 5
    N=2*g.nt-1; vs=np.cos(np.pi*np.arange(N+1)/N)[::-1]; F=np.concatenate([b.U,b.U[:,::-1]],1)[:,::-1]
    W=F.copy(); W[...,LG]=np.log(F[...,LG]); ts=np.pi/2*np.sinh(g.al*vs)/np.sinh(g.al); W[...,2]=(F[...,2]-F[...,4])/np.sin(ts)[None]**2
    sp=[RB(g.y,vs,W[...,f],kx=5,ky=5,s=0) for f in range(nf)]; c=RB(g.y,vs,F[...,3]/F[...,1]*fac,kx=5,ky=5,s=0)
    yi=h.y[1:-1] if maponly is None else maponly; lnR=lambda y:np.log(fd2.Rof(y,g.pw)); gy=lambda y:fd2.gof(y,g.pw)[0]   # dy/ds=gy(y), s=-lnR
    # target angles as source v: theta=(pi/2) sinh(al v)/sinh(al) with the SOURCE al
    sh=np.sinh(g.al); vt=np.arcsinh(h.th*2/np.pi*sh)/g.al; dz=lambda v:-np.sin(np.pi/2*np.sinh(g.al*v)/sh)*np.pi/2*g.al*np.cosh(g.al*v)/sh   # dz/dv
    f=lambda v,y:c.ev(y,np.full_like(y,v))*dz(v)*gy(y)      # s=-lnR so dy/ds=-gy; dy/dv along the orthogonal curve
    Y=np.empty((len(yi),nt)); y=yi.copy(); Y[:,0]=y; v=1.
    for j in range(1,nt):
        n=6; hh=(vt[j]-v)/n
        for k in range(n):
            k1=f(v,y);k2=f(v+hh/2,y+hh/2*k1);k3=f(v+hh/2,y+hh/2*k2);k4=f(v+hh,y+hh*k3); y=y+hh/6*(k1+2*k2+2*k3+k4); v+=hh
        Y[:,j]=y
    if maponly is not None: return Y[:,-1]
    if np.diff(Y,axis=0).min()<=0: print('  orth: not monotone'); return None
    V=h.ads(); V[0]=b.U[0,0]*0+h.dbc(b.a)[0]; V[-1]=h.dbc(b.a)[-1] if not h.ir else np.array([[sp0 for sp0 in [0]*nf]]*nt)*0.+regrid(g,b.U,h)[-1]; S=-lnR(Y); s0=-lnR(yi)
    dY=np.empty_like(Y); Yf=np.vstack([np.zeros((1,nt)),Y,np.ones((1,nt))])
    for j in range(nt): dY[:,j]=MI(h.y,Yf[:,j],k=5).derivative()(yi)
    A=dY*gy(yi)[:,None]/gy(Y)       # ds/ds'
    for j in range(nt):
        w=[sp[k].ev(Y[:,j],np.full(ny-2,vt[j])) for k in range(nf)]; Q=[np.exp(w[k]) if k in (0,1,4) else w[k] for k in range(nf)]; Q[2]=Q[4]+(1-h.z[j]**2)*w[2]
        co=Q[3]/Q[1]*fac; B=-co; e=S[:,j]-s0; sn2=1-h.z[j]**2
        V[1:-1,j,0]=Q[0]*np.exp(2*e); V[1:-1,j,1]=Q[1]*A[:,j]**2; V[1:-1,j,3]=(Q[3]+Q[1]*B)*A[:,j]; V[1:-1,j,2]=Q[2]+sn2*(2*Q[3]*B+Q[1]*B*B); V[1:-1,j,4]=Q[4]; V[1:-1,j,5]=Q[5]*np.exp(e); V[1:-1,j,6]=Q[6]
    V[:,0]=h.dbc(b.a)[:,0]
    if verb: print('  max shift in s %.3f'%np.abs(S-s0[:,None]).max(),'A range',A.min(),A.max(),'min Q2',V[...,2].min())
    if verb:
        h.setref(V.copy()); R=np.abs(h.F(V,b.a)[0]); print('  pulled-back residual per field',R.max((0,1)),'at',[(round(float(h.y[i]),3),round(float(h.th[j]),4)) for i,j in [np.unravel_index(R[...,k].argmax(),R.shape[:2]) for k in range(nf)]]); print('  away from axis',R[:,h.th>.03].max((0,1)))
    h.setref(lowpass(h,V,.7)); r=psolve(h,V,b.lam(),itmax=10,verb=verb)
    if r is None: return None
    if verb==0: print('  orth: shift %.2f par'%np.abs(S-s0[:,None]).max(),np.round(par,3),'al %.2f'%h.al,flush=True)
    Uold=b.U; b.g=h; b.U=r[0]; b.cur=None
    if b.tan is not None: 
        o=b.tan; top=lambda gg,UU,T:float((T[...,6]@gg.wax)[(UU[...,6]@gg.wax).argmax()]); before=top(g,Uold,o[0]); b.tan=None; b.tangent()   # orientation: the peak of the scalar on the axis must keep growing (or falling), which does not depend on coordinates
        if before*top(h,b.U,b.tan[0])<0: b.tan=(-b.tan[0],-b.tan[1])
    return True
def shear(b): U=b.U[1:-1,1:]; return (np.sqrt(1-b.g.z[1:]**2)[None]*np.abs(U[...,3])/np.sqrt(U[...,1]*U[...,2])).max()
if __name__=='__main__':
    b=Br.load(sys.argv[1],'tt','q'); b.tangent(-1); b.rec('before'); print('shear',shear(b),'Q3',np.abs(b.U[...,3]).max()); t=time.time(); print(orth(b,verb=1,fac=float(sys.argv[2])),time.time()-t); b.rec('after'); b.save('o'); print('Q3',np.abs(b.U[...,3]).max(),shear(b)); print(kpar(b),b.g.par,alfor(b),b.g.al)
