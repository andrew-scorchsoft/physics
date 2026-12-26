"""C2 log-spline profiles; CMA for min vB2 at joint>=margin; then finite-k scan. argv: xi L J T margin"""
import numpy as np,sys
from scipy.interpolate import make_interp_spline as mis
from cma import cma
from prof import thermo
from fk import BG
def build(p,xi,L,J,D=2.,umax=6.):
    kn=-L*(np.arange(J)/(J-1.))[::-1]**1.3
    uv=np.array([-L-3.,-L-2.,-L-1.]) ; x=np.r_[uv,kn]
    lu=np.clip(p[:J],-8,np.log(umax*3));lw=np.clip(p[J:],-9,4)
    U=mis(x,np.r_[lu[0]+2*D*(uv+L),lu],k=5,bc_type=([(1,2*D),(2,0.)],[(2,0.),(3,0.)]));W=mis(x,np.r_[lw[0]+(uv+L),lw],k=5,bc_type=([(1,1.),(2,0.)],[(2,0.),(3,0.)]))
    a=x[0]
    def ev(S,s,l):
        m=l<a;v=np.where(m,S(a)+s*(l-a),S(np.maximum(l,a)));return v,np.where(m,s,S(np.maximum(l,a),1)),np.where(m,0,S(np.maximum(l,a),2))
    g=np.r_[np.linspace(a,0,4001)];lwv,_,_=ev(W,1.,g);I=np.trapezoid(np.exp(lwv),g)+np.exp(W(a));A=np.log(1+xi)/I
    def fun(l):
        l=np.asarray(l,float);v,v1,v2=ev(U,2*D,l);t,t1,t2=ev(W,1.,l);u=np.exp(np.minimum(v,5));w=A*np.exp(np.minimum(t,9))
        return [u,u*v1,u*(v1**2+v2),w,w*t1,w*(t1**2+t2)]
    return fun,kn
def scan(F,l0,ks,N1=3500,N2=700):
    b=BG(F,l0);b.setup(N1=N1,N2=N2);return b,b.scan(ks)
if __name__=='__main__':
    xi,L,J,T,mg=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]);l0=-L-7
    def ev(p):
        F,_=build(p,xi,L,J)
        try:e,g,v,x=thermo(F,l0,700)
        except Exception:return 9,-1
        if g is None or not np.isfinite(g) or not np.isfinite(v):return 9,-1
        return np.log(v)+1e-4*np.sum(np.maximum(np.abs(np.diff(p[:J],2))-3,0)),g-mg
    kn=build(np.zeros(2*J),xi,L,J)[1];x0=np.r_[np.log(.02)+kn,.5*kn]
    f,p=cma(ev,x0,.3,T,0);np.save(f'spl_{xi}_{L}.npy',p);F,_=build(p,xi,L,J);e,g,v,x=thermo(F,l0,8000)
    ks=np.exp(np.linspace(np.log(1e-4),np.log(300*np.exp(L)),40));b,dt=scan(F,l0,ks);i=np.where(dt[1:]*dt[:-1]<0)[0]
    print('xi %.3f L %g vB2 %.5f %.5f RN %.4f E %.1e joint %.4f logqh %.1f crossings at k'%(x,L,v,b.vB2,3/(4+x),e,g,b.logq(0.)),ks[i],'e^L=%.0f'%np.exp(L))
    u,_,_,w,_,_=F(kn);print('  l',np.round(kn,2),'\n  u',np.round(u,2),'\n  w',np.round(w,3),flush=True)
